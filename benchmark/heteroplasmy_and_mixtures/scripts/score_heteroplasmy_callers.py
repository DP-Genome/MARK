#!/usr/bin/env python3
"""Score the heteroplasmy callers (minimum minor-allele fraction 0.05) on the mixtures and the real libraries.

Records for the same base change (a complex allele split into single-base records) are added up, as MARK does.
A caller reports a point heteroplasmy at a position when it gives the position a minor allele at 5% or more and a
major allele at 95% or less. For callers that report alternative alleles only (LoFreq, Mutect2, freebayes in
pooled-continuous mode), the reference allele takes the remainder (1 - sum of the alternative fractions). Mutserve
gives major and minor bases with their levels (its .txt output).
Mixtures: the ten positions where DNA 007 and 2800M differ are true heteroplasmies at the fraction counted by
expected_caller_mixtures.py; every other heteroplasmy is listed as "other". Real libraries: every heteroplasmy is
listed as "other", and DNA 007 460C is shown on its own. "Other" does not mean false: 385G in DNA 007 is seen on both
platforms and is consistent with a low-level heteroplasmy (see the paper).
Writes tables/caller_mixtures_results.csv, tables/caller_other_calls.csv, tables/caller_other_positions.csv.
"""
import glob, os, re, subprocess
from collections import defaultdict
import pandas as pd

D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CC = "/path/to/caller_comparison"
BT = "bcftools"
REGB = f"{D}/../../linearized_regions.bed"
rcrs = lambda lin: (lin + 8284) % 16569 or 16569
HP = [(rcrs(int(l.split()[1]) + 1), rcrs(int(l.split()[2]))) for l in open(REGB) if len(l.split()) >= 4]
EXCL = {310, 16182, 16183}
in_hp = lambda p: any(a <= p <= b for a, b in HP)
LIB_SAMPLE = {"1_2800M_S5": "2800M", "DNA007-R1_S3": "DNA007", "DNA007-R2_S5": "DNA007", "DNA007-R3_S4": "DNA007",
              "minion2_sup2026_barcode04": "2800M", "minion2_sup2026_barcode05": "2800M",
              "minion2_sup2026_barcode06": "2800M", "MTC_SUP2026_barcode19": "DNA007",
              "MTC_SUP2026_barcode20": "DNA007", "MTC_SUP2026_barcode21": "DNA007",
              "8_NIST_C_S7": "NIST C", "9_NIST_B_S4": "NIST B", **{f"minion2_sup2026_barcode0{i}": "NIST C" for i in (1, 2, 3)},
              **{f"minion2_sup2026_barcode0{i}": "NIST B" for i in (7, 8, 9)}}
CALLERS = {  # name: (folder of VCFs or Mutserve txts for mixtures, folder for real libraries, kind)
    "Mutserve 2.0.3": (f"{D}/calls_2s/mutserve_sb", f"{D}/calls_2s/mutserve_sb", "mutserve"),
    "Mutserve 2.0.3, reads on one strand": (f"{D}/calls/mutserve", f"{D}/calls/mutserve", "mutserve"),
    "LoFreq 2.1.5": (f"{D}/calls/lofreq", f"{CC}/calls/full/lofreq", "vcf"),
    "GATK Mutect2 (mito)": (f"{D}/calls/mutect2", f"{CC}/calls/full/mutect2", "vcf"),
    "MARK": (f"{D}/calls/mark", f"{D}/calls/mark", "vcf"),
}

def sites_vcf(path):
    """position -> {base: fraction} of the PASS SNV alleles"""
    out = subprocess.run(f"{BT} norm -m -any --atomize {path} 2>/dev/null | {BT} view -H 2>/dev/null",
                         shell=True, capture_output=True, text=True).stdout
    s = defaultdict(dict)
    for l in out.splitlines():
        x = l.split("\t")
        if len(x[3]) != 1 or len(x[4]) != 1 or x[6] not in ("PASS", "."): continue
        info = dict(kv.split("=", 1) for kv in x[7].split(";") if "=" in kv)
        fmt = dict(zip(x[8].split(":"), x[9].split(":"))) if len(x) > 9 else {}
        if "AO" in fmt and "DP" in fmt:                                        # freebayes: AD = ref,alt after splitting
            ad = fmt.get("AD", ".").split(",")
            if fmt["DP"] in (".", "0") or len(ad) < 2 or ad[-1] == ".": continue
            af = int(ad[-1]) / int(fmt["DP"])
        else:
            af = float((fmt.get("AF") or info.get("AF") or "0").split(",")[0])
        d = s[rcrs(int(x[1]))]                 # one base change split out of several complex alleles: add them up
        d[x[4]] = d.get(x[4], 0.0) + af; d["_ref"] = x[3]
    for p, d in s.items():
        ref = d.pop("_ref"); d[ref] = max(0.0, 1 - sum(d.values()))
    return s

def sites_mutserve(path):
    s = {}
    for l in open(path).read().splitlines()[1:]:
        x = l.split("\t")
        if x[1] != "PASS": continue
        d = {x[6]: float(x[7] or x[5])}
        if x[8] not in ("-", ""): d[x[8]] = float(x[9])
        s[rcrs(int(x[2]))] = d
    return s

def hets(s):
    """positions with a minor allele >= 0.05 and a major allele <= 0.95: position -> (major, minor, minor fraction)"""
    out = {}
    for p, d in s.items():
        al = sorted(d.items(), key=lambda kv: -kv[1])
        if len(al) > 1 and al[1][1] >= 0.05 and al[0][1] <= 0.95:
            out[p] = (al[0][0], al[1][0], al[1][1])
    return out

def load(folder, lib, kind):
    if kind == "mutserve":
        f = next(iter(glob.glob(f"{folder}/{lib}.txt") + glob.glob(f"{folder}/{lib}_2s.txt")), None)
        return sites_mutserve(f) if f else None
    f = f"{folder}/{lib}.vcf.gz"
    return sites_vcf(f) if os.path.exists(f) else None

exp = pd.read_csv(f"{D}/tables/caller_mixtures_expected.csv")
mix_rows, other_rows, other_pos = [], [], []
for cname, (mfold, rfold, kind) in CALLERS.items():
    for mix, g in exp.groupby("mixture"):
        s = load(mfold, mix, kind)
        if s is None: continue
        h = hets(s)
        for r in g.itertuples():
            d = s.get(r.rcrs_pos, {})
            mix_rows.append(dict(caller=cname, mixture=mix, platform=r.platform, minor_sample=r.minor_sample,
                                 nominal=r.nominal, rcrs_pos=r.rcrs_pos, true_fraction=r.true_fraction,
                                 reported_fraction=d.get(r.minor_base, 0.0), detected=r.rcrs_pos in h))
        fp = [p for p in h if p not in set(g.rcrs_pos)]
        other_rows.append(dict(caller=cname, set="mixture", library=mix, platform=g.platform.iloc[0], sample="mixture",
                               other_all=len(fp), other_excl=sum(p in EXCL for p in fp),
                               other_hp=sum(in_hp(p) and p not in EXCL for p in fp),
                               other_other=sum(not in_hp(p) and p not in EXCL for p in fp), het_460=None))
        other_pos += [dict(caller=cname, library=mix, rcrs_pos=p, minor=h[p][1], fraction=round(h[p][2], 3)) for p in fp]
    for lib, sample in LIB_SAMPLE.items():
        s = load(rfold, lib, kind)
        if s is None: continue
        h = hets(s); fp = [p for p in h if not (sample == "DNA007" and p == 460)]
        other_rows.append(dict(caller=cname, set="real", library=lib, platform="Illumina" if re.search(r"_S\d+$", lib) else "Nanopore",
                               sample=sample, other_all=len(fp), other_excl=sum(p in EXCL for p in fp),
                               other_hp=sum(in_hp(p) and p not in EXCL for p in fp),
                               other_other=sum(not in_hp(p) and p not in EXCL for p in fp),
                               het_460=(round(h[460][2], 3) if 460 in h else 0) if sample == "DNA007" else None))
        other_pos += [dict(caller=cname, library=lib, rcrs_pos=p, minor=h[p][1], fraction=round(h[p][2], 3)) for p in fp]
M = pd.DataFrame(mix_rows); F = pd.DataFrame(other_rows); P = pd.DataFrame(other_pos)
M.to_csv(f"{D}/tables/caller_mixtures_results.csv", index=False); F.to_csv(f"{D}/tables/caller_other_calls.csv", index=False)
P.to_csv(f"{D}/tables/caller_other_positions.csv", index=False)
M["band"] = pd.cut(M.true_fraction, [0, 0.045, 0.075, 0.15, 0.3, 1], labels=["<4.5%", "~5%", "~10%", "~20%", "~50%"])
print("Mixtures: true heteroplasmies detected (sites), by platform and true fraction")
print(M.groupby(["caller", "platform", "band"], observed=True).detected.agg(["sum", "size"]).unstack("band").to_string())
d = M[M.detected]; d = d.assign(err=(d.reported_fraction - d.true_fraction) * 100)
print("\nReported minus true fraction (percentage points), detected sites: median [min, max]")
print(d.groupby(["caller", "platform"]).err.agg(["median", "min", "max"]).round(2).to_string())
print("\nOther heteroplasmies per library (median, max): outside excluded sites and HP regions / in HP regions")
print(F.groupby(["caller", "set", "platform"])[["other_other", "other_hp", "other_excl"]].agg(["median", "max"]).to_string())
print("\nDNA 007 460C reported as heteroplasmy (minor fraction; 0 = not):")
print(F[F.het_460.notna()].pivot_table(index="library", columns="caller", values="het_460").to_string())
