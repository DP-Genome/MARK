#!/usr/bin/env python3
"""Score MARK on the read mixtures (runs_contamination/<platform>/<batch>/<mixture>/).

Profiles: each sample's SNV calls (trimmed_clean.vcf) in its own baseline run (<sample>-alone). A position is
'differing' when the two samples' calls there differ (one has a variant the other lacks, or different bases).
True minor fraction at a differing position: share of MIN.-tagged reads among the reads with a base aligned there in
MARK's final alignment (trimmed_sorted.bam). Reported: MARK's heteroplasmy VCF (trimmed_heteroplasmy.vcf, HET_AF),
the fraction of the minor sample's base (1 - HET_AF of the major base when the minor base is the reference).
Writes tables/contamination_calls.csv (one row per mixture: called profile against the major sample's), tables/contamination_sites.csv
(one row per mixture x differing position) tables/contamination_other_het.csv
(heteroplasmies at other positions) and tables/contamination_check.csv (the mixture check of each library).
"""
import glob, os, re, sys
import pandas as pd, pysam

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = sys.argv[1] if len(sys.argv) > 1 else "runs_contamination"
rc = lambda lin: (lin + 8284) % 16569 or 16569
SN = {"2800M": "2800M", "DNA007": "DNA 007", "NISTB": "NIST B", "NISTC": "NIST C"}

def vcf(p):
    out = []
    for l in open(p):
        if l.startswith("#"): continue
        c = l.rstrip("\n").split("\t"); info = dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)
        out.append(dict(pos=int(c[1]), ref=c[3], alt=c[4], info=info))
    return out
def snvs(p): return {r["pos"]: r["alt"] for r in vcf(p) if len(r["ref"]) == 1 and len(r["alt"]) == 1}

lib = {}
for d in glob.glob(f"{B}/{RUNS}/*/batch*/*/"):
    if os.path.exists(f"{d}{os.path.basename(d[:-1])}_trimmed_clean.vcf"):
        lib[(d.split("/")[-4], os.path.basename(d[:-1]).removesuffix("_S1"))] = d
pre = lambda d: f"{d}{os.path.basename(d[:-1])}"                  # file prefix: the library folder name
calls, sites, other = [], [], []
for (plat, name), d in sorted(lib.items()):
    m = re.match(r"(\w+)-(\w+)-([\dp]+)$", name)
    if not m: continue
    a, b, f = m.group(1), m.group(2), float(m.group(3).replace("p", ".")) / 100
    if (plat, f"{a}-alone") not in lib or (plat, f"{b}-alone") not in lib: continue
    P = {s: snvs(f"{pre(lib[(plat, s + '-alone')])}_trimmed_clean.vcf") for s in (a, b)}
    refseq = {}
    got = snvs(f"{pre(d)}_trimmed_clean.vcf")
    calls.append(dict(platform=plat, mixture=name, major=a, minor=b, f=f,
                      major_missing=" ".join(f"{rc(p)}{P[a][p]}" for p in sorted(set(P[a]) - set(got))),
                      minor_called=" ".join(f"{rc(p)}{got[p]}" for p in sorted(set(got) - set(P[a]))),
                      same_as_major=got == P[a], same_as_minor=got == P[b]))
    het = vcf(f"{pre(d)}_trimmed_heteroplasmy.vcf")
    H = {}
    for r in het:
        if len(r["ref"]) == 1 and len(r["alt"]) == 1: H.setdefault(r["pos"], {})[r["alt"]] = float(r["info"]["HET_AF"]); H[r["pos"]]["_ref"] = r["ref"]; H[r["pos"]]["_rt"] = r["info"].get("RegionType", "")
    diff = sorted(p for p in set(P[a]) | set(P[b]) if P[a].get(p) != P[b].get(p))
    bam = pysam.AlignmentFile(f"{pre(d)}_trimmed_sorted.bam")
    for p in diff:
        n = {"MAJ": 0, "MIN": 0}
        for col in bam.pileup("NC_012920.1_linearized", p - 1, p, truncate=True, stepper="nofilter", max_depth=10**8):
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip: continue
                n[pr.alignment.query_name[:3]] = n.get(pr.alignment.query_name[:3], 0) + 1
        dp = n["MAJ"] + n["MIN"]; ref = bam.header and None
        h = H.get(p, {}); minor_base = P[b].get(p); major_base = P[a].get(p)
        if minor_base:  rep = h.get(minor_base)
        else:           rep = (1 - h[major_base]) if major_base in h else None
        sites.append(dict(platform=plat, mixture=name, major=a, minor=b, f=f, rcrs_pos=rc(p),
                          major_base=major_base or "ref", minor_base=minor_base or "ref", depth=dp,
                          true_fraction=n["MIN"] / dp if dp else None, reported=rep is not None,
                          reported_fraction=rep, region=h.get("_rt", "")))
    for p, h in H.items():
        if p in diff: continue
        for alt, af in h.items():
            if alt.startswith("_"): continue
            other.append(dict(platform=plat, mixture=name, f=f, rcrs_pos=rc(p), alt=alt, het_af=af, region=h["_rt"]))
pd.DataFrame(calls).to_csv(f"{B}/tables/contamination_calls.csv", index=False)
pd.DataFrame(sites).to_csv(f"{B}/tables/contamination_sites.csv", index=False)
# mixture check: flagged?, estimated share, bases (from <lib>_mixture_check.tsv)
mix = []
for (plat, name), d in sorted(lib.items()):
    f = f"{pre(d)}_mixture_check.tsv"
    if not os.path.exists(f): continue
    h = open(f).read().splitlines()
    share = next((float(re.search(r"([\d.]+)%", l).group(1)) / 100 for l in h if l.startswith("# estimated share")), 0.0)
    bases = next((l.split(": ", 1)[1] for l in h if l.startswith("# its bases")), "")
    amps = next((l.split(": ", 1)[1] for l in h if l.startswith("# amplicons")), "")
    mix.append(dict(platform=plat, mixture=name, flagged="EVIDENCE" in h[0], est_share=share, bases=bases, amplicons=amps))
if mix: pd.DataFrame(mix).to_csv(f"{B}/tables/contamination_check.csv", index=False)
pd.DataFrame(other).to_csv(f"{B}/tables/contamination_other_het.csv", index=False)
print(len(calls), "mixtures,", len(sites), "site rows,", len(other), "other heteroplasmies")
