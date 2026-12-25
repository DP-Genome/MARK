#!/usr/bin/env python3
"""Simulated heteroplasmy: write a second base into a known share of the real reads at ten positions.

For one library per sample and platform (the same reads as the '<S>-alone' baseline of the mixture test: Illumina
1,200,000 read pairs, nanopore 28,000 reads, drawn with seed 1 from the libraries in make_contamination_mixtures.py):
  1. the raw reads are aligned with minimap2 (map-ont, or sr for each Illumina read file) to find, in every read, the
     base at each test position (tables/positions.tsv, one per amplicon);
  2. at each position a set share of the molecules covering it (an Illumina pair is one molecule; both reads are
     changed where they cover it) is drawn at random, and in their reads the base is changed to the transition
     (on reverse reads, its complement). Base qualities are kept. The ten positions are drawn independently;
  3. the edited reads are written as the raw FASTQ, in the original order, and run through full MARK.
The levels 1, 2, 3, 5, 7, 10, 15, 20, 30 and 50% are placed on the ten positions in a different order for each
sample (rotated by 3 per sample), so every position carries a different level in each sample.
usage: make_simulated_heteroplasmy.py <ILMN|ONT> <out dir> <sample ...>   -> <S>-spike files and <S>-spike.design.tsv
"""
import gzip, os, random, subprocess, sys, collections, pysam
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MIXS = f"{HERE}/scripts/make_contamination_mixtures.py"
REF = f"{HERE}/../../linearized_mtdna.fasta"
LEVELS = [0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30, 0.50]
ORDER = ["2800M", "DNA007", "NISTB", "NISTC"]
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
POS = [l.rstrip("\n").split("\t") for l in open(f"{HERE}/tables/positions.tsv")][1:]
PY = sys.executable

def main(plat, out, samples):
    os.makedirs(out, exist_ok=True); tmp = f"{out}/_tmp"; os.makedirs(tmp, exist_ok=True)
    ends = ["_S1_R1_001.fastq.gz", "_S1_R2_001.fastq.gz"] if plat == "ILMN" else [".fastq.gz"]
    for s in samples:
        subprocess.run([PY, MIXS, plat, tmp, f"{s}-alone"], check=True)
        src = [f"{tmp}/{s}-alone{e}" for e in ends]
        # 1. where each test position sits in each raw read
        hits = collections.defaultdict(list)            # lin pos -> [(molecule, file k, offset, strand)]
        want = {int(p[1]): p for p in POS}
        for k, f in enumerate(src):
            bam = f"{tmp}/{s}.{k}.bam"
            subprocess.run(f"minimap2 -t 6 -ax {'sr' if plat == 'ILMN' else 'map-ont'} --secondary=no {REF} {f} "
                           f"2>/dev/null | samtools view -b -F 0x904 -o {bam} -", shell=True, check=True)
            for a in pysam.AlignmentFile(bam):
                if a.is_unmapped: continue
                L = a.infer_read_length()
                for qp, rp in a.get_aligned_pairs(matches_only=True):
                    if rp + 1 in want:
                        off = L - 1 - qp if a.is_reverse else qp
                        hits[rp + 1].append((a.query_name, k, off, a.is_reverse))
        # 2. draw the molecules and plan the edits
        rot = 3 * ORDER.index(s); rng = random.Random(7 + rot)
        edits = collections.defaultdict(list)            # (file k, read name) -> [(offset, base)]
        design = []
        for i, p in enumerate(POS):
            lin, alt = int(p[1]), p[4]; lvl = LEVELS[(i + rot) % 10]
            mols = sorted({h[0] for h in hits[lin]}); pick = set(rng.sample(mols, round(lvl * len(mols))))
            for name, k, off, rev in hits[lin]:
                if name in pick: edits[(k, name)].append((off, COMP[alt] if rev else alt))
            design.append((p[0], lin, p[2], p[3], alt, lvl, len(mols), len(pick)))
        # 3. write the edited reads
        done = collections.Counter()
        for k, (f, e) in enumerate(zip(src, ends)):
            with gzip.open(f, "rt") as r, gzip.open(f"{out}/{s}-spike{e}", "wt", compresslevel=3) as w:
                while True:
                    h = r.readline()
                    if not h: break
                    seq, plus, q = r.readline(), r.readline(), r.readline()
                    name = h[1:].split()[0]
                    ed = edits.get((k, name))
                    if ed:
                        seq = list(seq)
                        for off, b in ed:
                            seq[off] = b; done[k] += 1
                        seq = "".join(seq)
                    w.write(h + seq + plus + q)
        with open(f"{out}/{s}-spike.design.tsv", "w") as d:
            d.write("amplicon\tlin_pos\trcrs\tref\talt\tlevel\tmolecules_covering\tmolecules_changed\n")
            for row in design: d.write("\t".join(map(str, row)) + "\n")
        print(f"{plat} {s}-spike: bases changed {dict(done)}", flush=True)
        for f in src: os.remove(f)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
