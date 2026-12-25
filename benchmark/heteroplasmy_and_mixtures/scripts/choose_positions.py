#!/usr/bin/env python3
"""Pick one test position per amplicon for the simulated heteroplasmies: in the part of the insert that no other
amplicon covers (else anywhere in the insert), at least 10 bases from its ends, at least 5 bases from homopolymer regions and excluded sites, and at least 3 bases from any position
where any of the four samples differs from the reference or shows a minor allele >= 3% in the baseline runs
(each library alone, from run_contamination.sh). The base written is the transition of the reference base. Closest to the middle wins."""
import glob, os, pysam
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = os.path.dirname(os.path.dirname(HERE))   # the MARK repository
MIX = f"{HERE}/runs_contamination"
ins = [l.split() for l in open(f"{PIPE}/CRM_Nested_inserts.bed") if not l.startswith("#")]
ins = [(int(a), int(b), n.split("_")[0]) for _, a, b, n, *_ in ins]
mask = set()
for l in open(f"{PIPE}/linearized_regions.bed"):
    c = l.split(); mask.update(range(int(c[1]) + 1 - 5, int(c[2]) + 1 + 5))
ref = pysam.FastaFile(f"{PIPE}/linearized_mtdna.fasta"); chrom = ref.references[0]
# variant and noisy positions in every baseline library
for bam in glob.glob(f"{MIX}/*/batch01/*-alone*/*_trimmed_sorted.bam"):
    b = pysam.AlignmentFile(bam)
    cov = b.count_coverage(chrom, 7700, 8900, quality_threshold=13)
    for i in range(1200):
        c = [cov[k][i] for k in range(4)]; n = sum(c); r = "ACGT".index(ref.fetch(chrom, 7700 + i, 7701 + i).upper())
        if n and (max(c) != c[r] or (n - c[r]) / n >= 0.03):
            mask.update(range(7700 + i + 1 - 3, 7700 + i + 1 + 4))
TS = {"A": "G", "G": "A", "C": "T", "T": "C"}
real = lambda lin: (lin + 8284) % 16569 or 16569
print("amplicon\tlin_pos\trcrs\tref\talt")
for k, (a, b, n) in enumerate(ins):
    lo = max(a, ins[k - 1][1]) if k else a; hi = min(b, ins[k + 1][0]) if k + 1 < len(ins) else b
    mid = (lo + hi) / 2
    ok = [p for p in range(lo + 11, hi - 9) if p not in mask] or [p for p in range(a + 11, b - 9) if p not in mask]
    p = min(ok, key=lambda x: abs(x - mid))
    r = ref.fetch(chrom, p - 1, p).upper()
    print(f"{n}\t{p}\t{real(p)}\t{r}\t{TS[r]}")
