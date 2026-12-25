#!/usr/bin/env python3
"""Score each caller's indels against the expected indels of the four samples, per library.

Expected (published for 2800M and DNA 007 [FBI, Cihlar 2020]; read majority for the C-tracts, tables/read_tracts.csv;
deletions of NIST B and NIST C, present in 95-100% of reads on both platforms):
  2800M 315.1C | DNA 007 315.1C, 573 C-tract insertion (length heteroplasmy; any 573.1C... allele counts) |
  NIST B 249del, 290-291del, 309.1C, 315.1C | NIST C 309.1C, 315.1C-315.3C, 523-524del
A caller finds an expected indel in a library when one of its alleles there contains it (a caller may write
309.1C 315.1C as one allele or as two). Every other indel allele the caller reports in the library is 'other'.
Writes tables/indel_score.csv and tables/indel_other.csv.
"""
import os
import pandas as pd
I = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = {"2800M": ["315.1C"], "DNA 007": ["315.1C", "573 C-tract"], "NIST B": ["249del", "290–291del", "309.1C", "315.1C"],
       "NIST C": ["309.1C", "315.1C–315.3C", "523–524del"]}
CALLERS = ["MARK", "bcftools", "HaplotypeCaller", "Mutect2", "DeepVariant", "Clair3", "LoFreq"]
d = pd.read_csv(f"{I}/tables/indel_calls.csv")
libs = d.drop_duplicates("library")[["library", "sample", "platform"]]
comp = lambda lab: ["573 C-tract"] if lab.startswith("573.1C") else lab.split(" ")
rows, other = [], []
for c in CALLERS:
    for _, L in libs.iterrows():
        got = d[(d.caller == c) & (d.library == L.library)]
        parts = {p for lab in got.indel for p in comp(lab)}
        for e in EXP[L["sample"]]:
            rows.append(dict(caller=c, library=L.library, sample=L["sample"], platform=L.platform, indel=e, found=e in parts))
        ex = [lab for lab in got.indel if not set(comp(lab)) <= set(EXP[L["sample"]])]
        other.append(dict(caller=c, library=L.library, sample=L["sample"], platform=L.platform, n_other=len(ex),
                          other=" ".join(ex)))
pd.DataFrame(rows).to_csv(f"{I}/tables/indel_score.csv", index=False)
pd.DataFrame(other).to_csv(f"{I}/tables/indel_other.csv", index=False)
s = pd.DataFrame(rows).groupby(["platform", "sample", "indel", "caller"]).found.agg(lambda x: f"{x.sum()}/{len(x)}").unstack("caller")[CALLERS]
o = pd.DataFrame(other).groupby(["platform", "caller"]).n_other.agg(["median", "max"]).unstack("caller")
pd.set_option("display.width", 250); print(s.to_string()); print(o.to_string())
