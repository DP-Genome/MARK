#!/usr/bin/env python3
"""True minor-sample fraction at each of the ten sites where DNA 007 and 2800M differ, in every mixture BAM.

Counted from the read names written by make_caller_mixtures.py (MAJ_ / MIN_), over the reads that have a base of quality
20 or more aligned at the site (as the callers count them). Writes tables/caller_mixtures_expected.csv.
"""
import glob, os
import pandas as pd
import pysam

D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CTG = "NC_012920.1_linearized"
lin = lambda r: (r - 8284) % 16569                       # rCRS -> linear (1-based)
# rCRS position: (reference base, 2800M base, DNA 007 base)
SITES = {16129: ("G", "G", "A"), 16223: ("C", "C", "T"), 16391: ("G", "G", "A"), 73: ("A", "A", "G"),
         199: ("T", "T", "C"), 204: ("T", "T", "C"), 207: ("G", "G", "A"), 250: ("T", "T", "C"),
         460: ("T", "T", "C"), 477: ("T", "C", "T")}

rows = []
for bam in sorted(glob.glob(f"{D}/bams/mix_*.bam")):
    name = os.path.basename(bam)[:-4]; _, plat, t1, t2, pct = name.split("_"); tag = f"{t1}_{t2}"
    minor = "DNA007" if tag.endswith("007min") else "2800M"
    with pysam.AlignmentFile(bam) as f:
        for r, (ref, b2800, b007) in SITES.items():
            p = lin(r) - 1
            n = {"MAJ": 0, "MIN": 0}; minor_base_reads = 0
            for col in f.pileup(CTG, p, p + 1, truncate=True, min_base_quality=20, stepper="nofilter",
                                max_depth=10**7, ignore_orphans=False):
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip: continue
                    o = pr.alignment.query_name[:3]; n[o] += 1
                    if pr.alignment.query_sequence[pr.query_position] == (b007 if minor == "DNA007" else b2800):
                        minor_base_reads += 1
            dp = n["MAJ"] + n["MIN"]
            rows.append(dict(mixture=name, platform=plat, minor_sample=minor, nominal=int(pct) / 100, rcrs_pos=r,
                             ref=ref, minor_base=b007 if minor == "DNA007" else b2800,
                             major_base=b2800 if minor == "DNA007" else b007, depth=dp,
                             true_fraction=n["MIN"] / dp if dp else float("nan"),
                             minor_base_fraction=minor_base_reads / dp if dp else float("nan")))
pd.DataFrame(rows).to_csv(f"{D}/tables/caller_mixtures_expected.csv", index=False)
print(pd.DataFrame(rows).pivot_table(index=["platform", "rcrs_pos"], columns="mixture", values="true_fraction").round(3).to_string())
