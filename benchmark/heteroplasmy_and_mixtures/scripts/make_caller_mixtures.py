#!/usr/bin/env python3
"""In-silico heteroplasmy: mix the final reads of two control samples at known fractions.

Neither published control has a point heteroplasmy inside the panel (2800M 8078R, DNA 007 1599R and 2413Y lie
outside it), so there is no true positive to detect in the real libraries. Mixing DNA 007 and 2800M reads gives one:
they differ at ten SNV positions in the panel (16129, 16223, 16391, 73, 199, 204, 207, 250, 460, 477), so a mixture
with a fraction f of one sample is a heteroplasmy of f at each of them.

For each platform and direction (major sample, minor sample) and each f, every amplicon gets T reads, of which
round(T*f) come from the minor library and the rest from the major one, drawn at random (seed 1). Amplicons are taken
from the read names (MARK writes _AmpN). T is the largest number both libraries can supply, capped at CAP, so every
amplicon is mixed at exactly f. Read names are prefixed MAJ_ / MIN_ so the true fraction at each position can be
counted afterwards (expected_caller_mixtures.py). Inputs are the prepared final alignments of the caller comparison (primer bases
hard-clipped); they are only read.
"""
import os, random, sys
from collections import defaultdict
import pysam

SRC = "/path/to/caller_comparison/bams/full"   # final alignments prepared with ../../scripts/prep_bams.py
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bams")
PAIRS = {  # platform: (2800M library, DNA 007 library)
    "ILMN": ("1_2800M_S5", "DNA007-R1_S3"),
    "ONT": ("minion2_sup2026_barcode04", "MTC_SUP2026_barcode19"),
}
CAP = {"ILMN": 8000, "ONT": 5000}
FRACS = [0.02, 0.05, 0.10, 0.20, 0.50]

def by_amp(lib):
    d = defaultdict(list)
    with pysam.AlignmentFile(f"{SRC}/{lib}.bam") as f:
        for a in f:
            if not a.is_unmapped and not a.is_secondary and not a.is_supplementary:
                d[a.query_name.rsplit("_", 1)[1]].append(a.to_string())
        hdr = f.header.to_dict()
    return d, hdr

os.makedirs(OUT, exist_ok=True)
for plat, (m2800, m007) in PAIRS.items():
    reads = {}; hdr = None
    for lib in (m2800, m007):
        reads[lib], hdr = by_amp(lib)
    for major, minor, tag in ((m2800, m007, "2800Mmaj_007min"), (m007, m2800, "007maj_2800Mmin")):
        for f in FRACS:
            if f == 0.5 and tag.startswith("007"): continue            # 50% is the same mixture either way
            name = f"mix_{plat}_{tag}_{int(f * 100):02d}"
            h = dict(hdr); h["RG"] = [{"ID": name, "SM": name, "PL": "ILLUMINA" if plat == "ILMN" else "ONT"}]
            rng = random.Random(1)
            tmp = f"{OUT}/{name}.unsorted.bam"
            with pysam.AlignmentFile(tmp, "wb", header=h) as out:
                for amp in sorted(reads[major]):
                    A, B = reads[major][amp], reads[minor].get(amp, [])
                    T = int(min(CAP[plat], len(A) / (1 - f), len(B) / f if f else 1e9))
                    nB = round(T * f); nA = T - nB
                    for lab, pool, n in (("MAJ", A, nA), ("MIN", B, nB)):
                        for s in rng.sample(pool, n):
                            a = pysam.AlignedSegment.fromstring(s, out.header)
                            a.query_name = f"{lab}_{a.query_name}"; a.set_tag("RG", name)
                            out.write(a)
            pysam.sort("-o", f"{OUT}/{name}.bam", tmp); os.remove(tmp); pysam.index(f"{OUT}/{name}.bam")
            print(name, flush=True)
