#!/usr/bin/env python3
"""Two read counts that read_tracts.csv does not include, from the final alignments of the SUP v5.2 nanopore libraries.
The sequence between two rCRS anchors of 10 bases is taken from every read that spans the tract, as in read_tracts.py.

  tables/read_tracts_nist_c_run2.csv   rCRS 303-315 in the three NIST C libraries of run 2: the four most common
                                       sequences, with the columns of read_tracts.csv
  tables/read_tracts_460_lengths.csv   rCRS 456-463, the tract that contains position 460, in the three DNA 007
                                       libraries: every length, with the number and share of the reads. The expected
                                       sequence is CCCCCCCC (460C), so the correct length is 8
"""
import collections, os, subprocess
import pandas as pd
I = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = "/path/to/final_bams"                                         # holds <library>_trimmed_sorted.bam and .bai
src = open(f"{I}/scripts/collect_indels.py").read().split("rows = []")[0]        # definitions only
src = src.replace('f"{C}/ref/linearized_mtdna.fasta"', repr(f"{I}/../../linearized_mtdna.fasta"))   # the copy in this repository
ci = {"__file__": f"{I}/scripts/collect_indels.py"}; exec(compile(src, "collect_indels", "exec"), ci)
L = ci["L"]

def tract(lib, a, b):
    """Counter of the sequences between the anchors around linear positions a-b"""
    left, right = L[a - 11:a - 1], L[b:b + 10]
    out = subprocess.run(["samtools", "view", f"{R}/{lib}_trimmed_sorted.bam", f"NC_012920.1_linearized:{a}-{b}"],
                         capture_output=True, text=True, check=True).stdout
    c = collections.Counter()
    for line in out.splitlines():
        s = line.split("\t")[9]; i = s.find(left)
        j = s.find(right, i + 10) if i >= 0 else -1
        if i >= 0 and j >= 0: c[s[i + 10:j]] += 1
    return c

rows = []
for lib in (f"MTC_SUP2026_barcode{i}" for i in (22, 23, 24)):
    c = tract(lib, *ci["WIN"]["HV2"]); n = sum(c.values())
    for r, (seq, m) in enumerate(c.most_common(4)):
        rows.append(dict(library=lib, sample="NIST C", platform="Nanopore", tract="HV2",
                         name=ci["name_tract"]("HV2", seq) or "rCRS", sequence=seq, reads=m, share=m / n, rank=r + 1))
pd.DataFrame(rows).to_csv(f"{I}/tables/read_tracts_nist_c_run2.csv", index=False)

rows = []
for lib in (f"MTC_SUP2026_barcode{i}" for i in (19, 20, 21)):
    c = tract(lib, 456 + 8285, 463 + 8285); n = sum(c.values()); ln = collections.Counter()
    for seq, m in c.items(): ln[len(seq)] += m
    for k in sorted(ln):
        rows.append(dict(library=lib, sample="DNA 007", platform="Nanopore", tract="456-463", length=k,
                         expected_length="yes" if k == 8 else "no", reads=ln[k], reads_spanning_tract=n, share=ln[k] / n))
pd.DataFrame(rows).to_csv(f"{I}/tables/read_tracts_460_lengths.csv", index=False)
