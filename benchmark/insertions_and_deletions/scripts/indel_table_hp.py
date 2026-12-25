#!/usr/bin/env python3
"""Every indel any caller reported in the libraries of the comparison, with which callers called it, whether it is one
of the expected indels (published, or in 95-100% of reads), and whether it lies in a homopolymer region or at an
excluded site (MARK v1.7 regions file, every run of 4 or more identical bases; within 1 base, for the anchor base).
Writes tables/indel_all_by_caller.csv (one row per sample, platform and indel; per caller: libraries called of the
libraries of that sample and platform) and tables/indel_false_positives.csv (one row per false indel call)."""
import os, pandas as pd
I = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = {"2800M": ["315.1C"], "DNA 007": ["315.1C", "573 C-tract"], "NIST B": ["249del", "290–291del", "309.1C", "315.1C"],
       "NIST C": ["309.1C", "315.1C–315.3C", "523–524del"]}
CALLERS = ["MARK", "bcftools", "HaplotypeCaller", "Mutect2", "DeepVariant", "Clair3", "LoFreq"]
mask = []
for l in open("/path/to/linearized_regions.bed"):
    c = l.split(); mask.append(((int(c[1]) + 1 + 8284) % 16569 or 16569, (int(c[2]) + 8284) % 16569 or 16569))
in_hp = lambda p: any(a - 1 <= p <= b + 1 for a, b in mask)
comp = lambda lab: ["573 C-tract"] if lab.startswith("573.1C") else lab.split(" ")
d = pd.read_csv(f"{I}/tables/indel_calls.csv")
d["expected"] = [set(comp(lab)) <= set(EXP[s]) or any(p in EXP[s] for p in comp(lab) if p[0].isdigit() and not p.startswith("16180"))
                 for lab, s in zip(d.indel, d["sample"])]
d["expected"] = [set(comp(lab)) <= set(EXP[s]) for lab, s in zip(d.indel, d["sample"])]
d["hp_region"] = d.rcrs.map(in_hp)
nlib = d.drop_duplicates("library").groupby(["sample", "platform"]).size()
F = d[~d.expected].copy(); F.to_csv(f"{I}/tables/indel_false_positives.csv", index=False)
rows = []
for (s, p, ind), g in d.groupby(["sample", "platform", "indel"]):
    r = dict(sample=s, platform=p, indel=ind, rcrs=int(g.rcrs.iloc[0]), expected=bool(g.expected.iloc[0]),
             homopolymer_region=bool(g.hp_region.iloc[0]), libraries=int(nlib[(s, p)]))
    for c in CALLERS: r[c] = int((g.caller == c).sum())
    rows.append(r)
T = pd.DataFrame(rows).sort_values(["platform", "sample", "expected", "rcrs"], ascending=[True, True, False, True])
T.to_csv(f"{I}/tables/indel_all_by_caller.csv", index=False)
fp = F.groupby(["caller", "platform", "hp_region"]).size().unstack(fill_value=0)
print(fp.reindex(pd.MultiIndex.from_product([CALLERS, ["Illumina", "Nanopore"]]), fill_value=0))
print(len(T), "rows;", T.expected.sum(), "expected")
