#!/usr/bin/env python3
"""Read-level truth for the three C-tracts in every library of the comparison: the sequence between two rCRS anchors
in every read that spans the tract, named as in collect_indels.py (name_tract). The majority sequence per library is
the expected allele. Writes tables/read_tracts.csv (library, sample, platform, tract, name, reads, share, rank)."""
import collections, importlib.util, os, subprocess
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); I = os.path.dirname(HERE)
spec = importlib.util.spec_from_file_location("ci", f"{HERE}/collect_indels.py")
src = open(f"{HERE}/collect_indels.py").read().split("rows = []")[0]          # definitions only
ci = {"__file__": f"{HERE}/collect_indels.py"}; exec(compile(src, "collect_indels", "exec"), ci)
C = "/path/to/caller_comparison"
ST = "samtools"; L = ci["L"]; rows = []
for lib, (sample, plat) in ci["LIBS"].items():
    for k, (a, b) in ci["WIN"].items():
        left, right = L[a - 1 - 10:a - 1], L[b:b + 10]
        out = subprocess.run([ST, "view", f"{C}/bams/full/{lib}.bam", f"NC_012920.1_linearized:{a}-{b}"],
                             capture_output=True, text=True).stdout
        c = collections.Counter()
        for line in out.splitlines():
            s = line.split("\t")[9]; i = s.find(left)
            j = s.find(right, i + len(left)) if i >= 0 else -1
            if i >= 0 and j >= 0: c[s[i + len(left):j]] += 1
        n = sum(c.values())
        for r, (seq, m) in enumerate(c.most_common(4)):
            rows.append(dict(library=lib, sample=sample, platform=plat, tract=k,
                             name=ci["name_tract"](k, seq) or "rCRS", sequence=seq, reads=m, share=m / n, rank=r + 1))
pd.DataFrame(rows).to_csv(f"{I}/tables/read_tracts.csv", index=False)
