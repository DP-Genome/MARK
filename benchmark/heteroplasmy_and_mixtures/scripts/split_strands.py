#!/usr/bin/env python3
"""Give half the reads of a BAM the reverse-strand flag (at random, seed 1), and nothing else.

MARK's cutadapt step turns every read to its primer orientation, so every read of a final alignment is on the forward
strand. Mutserve calls heteroplasmy only with reads on both strands (CoverageREV = 0 -> no heteroplasmy reported). The
strand flag does not change the sequence or qualities stored in the BAM (always in reference orientation), so this
only restores a two-strand look for Mutserve; it adds no information.
usage: split_strands.py <out_dir> <bam> [<bam> ...]   ->  <out_dir>/<lib>_2s.bam
"""
import os, random, sys
import pysam
out_dir = sys.argv[1]; os.makedirs(out_dir, exist_ok=True)
for src in sys.argv[2:]:
    lib = os.path.basename(src)[:-4]; dst = f"{out_dir}/{lib}_2s.bam"; rng = random.Random(1)
    with pysam.AlignmentFile(src) as i, pysam.AlignmentFile(dst, "wb", template=i) as o:
        for a in i:
            if rng.random() < 0.5: a.is_reverse = not a.is_reverse
            o.write(a)
    pysam.index(dst); print(dst)
