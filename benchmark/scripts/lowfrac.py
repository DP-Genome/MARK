#!/usr/bin/env python3
"""Low-fraction calls (possible heteroplasmies) from the callers that report allele fractions, at full depth.

No point heteroplasmy inside the panel has been published for DNA 007 or 2800M. Calls here are not all false: 385G in
DNA 007 is seen on both platforms and is consistent with a low-level heteroplasmy (see the paper). Counted outside the excluded sites (310, 16182, 16183) and the
homopolymer regions, and in all.
Callers: GATK Mutect2 (mito mode, FilterMutectCalls PASS), Mutserve 2.0.3 (PASS), LoFreq 2.1.5 (PASS).
Writes tables/full_lowfrac_by_library.csv and tables/full_lowfrac_positions.csv.
"""
import glob, os, re, subprocess
import pandas as pd

C = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BT = "bcftools"
REF = f"{C}/../linearized_mtdna.fasta"
REG = f"{C}/../linearized_regions.bed"
rcrs = lambda lin: (lin + 8284) % 16569 or 16569
HP = [(rcrs(int(l.split()[1]) + 1), rcrs(int(l.split()[2]))) for l in open(REG) if len(l.split()) >= 4]
masked = lambda p: p in (310, 16182, 16183) or any(a <= p <= b for a, b in HP)
CALLERS = {"mutect2": "GATK Mutect2 (mito)", "mutserve": "Mutserve 2.0.3", "lofreq": "LoFreq 2.1.5"}
LO, HI = 0.05, 0.5

rows, pos = [], []
for c, name in CALLERS.items():
    for vcf in sorted(glob.glob(f"{C}/calls/full/{c}/*.vcf.gz")):
        if vcf.endswith((".raw.vcf.gz", ".unfiltered.vcf.gz", ".filtered.vcf.gz")): continue
        lib = os.path.basename(vcf)[:-7]
        plat = "Illumina" if re.search(r"_S\d+$", lib) else "Nanopore"
        out = subprocess.run(f"{BT} norm -m -any --atomize -f {REF} {vcf} 2>/dev/null | {BT} view -H 2>/dev/null",
                             shell=True, capture_output=True, text=True).stdout
        n_all = n_unmasked = 0
        for l in out.splitlines():
            x = l.split("\t")
            if len(x[3]) != 1 or len(x[4]) != 1 or x[6] not in ("PASS", "."): continue
            info = dict(kv.split("=", 1) for kv in x[7].split(";") if "=" in kv)
            fmt = dict(zip(x[8].split(":"), x[9].split(":"))) if len(x) > 9 else {}
            af = float((fmt.get("AF") or info.get("AF") or "0").split(",")[0])
            if not (LO <= af < HI): continue
            p = rcrs(int(x[1])); n_all += 1
            if not masked(p):
                n_unmasked += 1; pos.append(dict(caller=name, platform=plat, library=lib, rcrs_pos=p, alt=x[4], af=round(af, 3)))
        rows.append(dict(caller=name, platform=plat, library=lib, lowfrac_all=n_all, lowfrac_unmasked=n_unmasked))
df = pd.DataFrame(rows); pp = pd.DataFrame(pos)
df.to_csv(f"{C}/tables/full_lowfrac_by_library.csv", index=False); pp.to_csv(f"{C}/tables/full_lowfrac_positions.csv", index=False)
print(f"PASS SNV calls with allele fraction {LO:.0%}-{HI:.0%} per library (median, range), outside excluded sites / HP regions:")
print(df.groupby(["caller", "platform"]).lowfrac_unmasked.agg(["median", "min", "max", "size"]).to_string())
if len(pp):
    print("\nmost frequent positions:")
    print(pp.groupby(["caller", "platform", "rcrs_pos", "alt"]).size().sort_values(ascending=False).head(15).to_string())
