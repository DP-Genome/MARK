#!/usr/bin/env python3
"""Mix the raw reads of two control libraries at a known fraction, for full MARK runs.

One library per sample and platform (raw FASTQs, as MARK gets them):
  Illumina: 2800M 1_2800M_S5, NIST B 9_NIST_B_S4, NIST C 8_NIST_C_S7 (run 1), DNA 007 DNA007-R1_S3 (run 2)
  nanopore SUP v5.2: 2800M barcode16, DNA 007 barcode19, NIST C barcode22 (run 2), NIST B barcode07 (run 1)
Each mixture has the same total per platform (Illumina N = 1,200,000 read pairs, nanopore N = 28,000 reads, about the
size of the smallest library): round(N*f) reads drawn at random (seed 1) from the minor library and the rest from the
major one, then shuffled. Read names get the prefix MAJ. or MIN. so the true fraction can be counted in MARK's final
alignment. Illumina pairs are drawn together (same record index in R1 and R2).
Sets: every sample contaminated by each of the other three at 0.5, 1, 2, 5 and 10%; DNA 007 and 2800M also mixed at
20% both ways and 50%; and each library alone (0%) at the same total, as the baseline.
usage: make_contamination_mixtures.py <ILMN|ONT> <out dir> [name ...]   (no names: list the mixture names)
"""
import gzip, os, random, subprocess, sys

ROOT = "/path/to/raw_reads"   # the FASTQ files from Zenodo, all in one folder
LIB = {"ILMN": {"2800M": "1_2800M_S5_R1_001.fastq",
                "NISTB": "9_NIST_B_S4_R1_001.fastq",
                "NISTC": "8_NIST_C_S7_R1_001.fastq",
                "DNA007": "DNA007-R1_S3_R1_001.fastq.gz"},
       "ONT": {"2800M": "MTC_SUP2026_barcode16.fastq",
               "NISTB": "minion2_sup2026_barcode07.fastq",
               "NISTC": "MTC_SUP2026_barcode22.fastq",
               "DNA007": "MTC_SUP2026_barcode19.fastq"}}
N = {"ILMN": 1_200_000, "ONT": 28_000}
S = ["2800M", "DNA007", "NISTB", "NISTC"]
pct = lambda f: f"{f * 100:g}".replace(".", "p")

def mixtures():
    out = [(s, None, 0.0) for s in S]
    for a in S:
        for b in S:
            if a != b:
                out += [(a, b, f) for f in (0.005, 0.01, 0.02, 0.05, 0.10)]
    out += [("2800M", "DNA007", 0.20), ("DNA007", "2800M", 0.20), ("2800M", "DNA007", 0.50)]
    return {(f"{a}-{b}-{pct(f)}" if b else f"{a}-alone"): (a, b, f) for a, b, f in out}

def opn(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)
def files(plat, s):
    r1 = os.path.realpath(f"{ROOT}/{LIB[plat][s]}")
    return [r1, r1.replace("_R1_", "_R2_")] if plat == "ILMN" else [r1]
def count(p):
    return int(subprocess.run(f"{'gzip -cd' if p.endswith('.gz') else 'cat'} '{p}' | wc -l", shell=True,
                              capture_output=True, text=True).stdout) // 4
def take(paths, idx, tag):
    """records with the given indices from each file (one list per file), name prefixed with tag"""
    want, res = set(idx), [[] for _ in paths]
    for k, p in enumerate(paths):
        with opn(p) as f:
            i = 0
            while True:
                h = f.readline()
                if not h: break
                rec = [h, f.readline(), f.readline(), f.readline()]
                if i in want:
                    rec[0] = "@" + tag + "." + rec[0][1:]; res[k].append("".join(rec))
                i += 1
    return res

if __name__ == "__main__":
    plat, out = sys.argv[1], sys.argv[2]; M = mixtures()
    if len(sys.argv) == 3: print("\n".join(M)); sys.exit()
    os.makedirs(out, exist_ok=True)
    for name in sys.argv[3:]:
        a, b, f = M[name]; rng = random.Random(1); n = N[plat]; nb = round(n * f); na = n - nb
        pa = files(plat, a); A = take(pa, rng.sample(range(count(pa[0])), na), "MAJ")
        B = take(files(plat, b), rng.sample(range(count(files(plat, b)[0])), nb), "MIN") if nb else [[] for _ in pa]
        order = list(range(na + nb)); rng.shuffle(order)
        ends = ["_S1_R1_001.fastq.gz", "_S1_R2_001.fastq.gz"] if plat == "ILMN" else [".fastq.gz"]
        for k, e in enumerate(ends):
            recs = A[k] + B[k]
            with gzip.open(f"{out}/{name}{e}", "wt", compresslevel=3) as g:
                g.writelines(recs[i] for i in order)
        print(f"{plat} {name}: {na} {a} + {nb} {b or '-'}", flush=True)
