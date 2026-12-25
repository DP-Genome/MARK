#!/usr/bin/env python3
"""Inputs for the caller comparison: MARK's final alignments, identical for every caller.

usage: prep_bams.py <out_dir> <bam> [<bam> ...]
Each BAM is copied with soft-clipped bases removed (soft clips turned into hard clips, so no caller can use primer
bases; v1.4.3 already hard-clips, the v1.4 reference run soft-clips), a read group with SM = library name added
(GATK needs one), sorted and indexed. The input BAMs are only read.
"""
import os, sys
import pysam

out_dir = sys.argv[1]; os.makedirs(out_dir, exist_ok=True)
for src in sys.argv[2:]:
    lib = os.path.basename(src).replace("_trimmed_sorted_cleaned.bam", "")
    dst = os.path.join(out_dir, f"{lib}.bam"); tmp = dst + ".unsorted.bam"
    with pysam.AlignmentFile(src) as inp:
        hdr = inp.header.to_dict(); hdr["RG"] = [{"ID": lib, "SM": lib, "PL": "ONT" if "minion" in lib.lower() or "MTC" in lib or "barcode" in lib else "ILLUMINA"}]
        with pysam.AlignmentFile(tmp, "wb", header=hdr) as out:
            for a in inp:
                if a.is_unmapped: continue
                cig = a.cigartuples or []
                lead = cig[0][1] if cig and cig[0][0] == 4 else 0
                tail = cig[-1][1] if len(cig) > 1 and cig[-1][0] == 4 else 0
                if lead or tail:
                    seq, qual = a.query_sequence, a.query_qualities
                    end = len(seq) - tail
                    new = [(5, lead)] if lead else []
                    new += [c for c in cig if c[0] != 4]
                    if tail: new.append((5, tail))
                    # keep any existing hard clips at the ends merged with the new ones
                    merged = []
                    for op, n in new:
                        if merged and merged[-1][0] == op == 5: merged[-1] = (5, merged[-1][1] + n)
                        else: merged.append((op, n))
                    a.query_sequence = seq[lead:end]; a.query_qualities = qual[lead:end] if qual is not None else None
                    a.cigartuples = merged
                for t in ("MD", "NM"): a.set_tag(t, None)   # stale after clipping; callers recompute from the reference
                a.set_tag("RG", lib)
                out.write(a)
    pysam.sort("-o", dst, tmp); os.remove(tmp); pysam.index(dst)
    print("prepared", dst, flush=True)
