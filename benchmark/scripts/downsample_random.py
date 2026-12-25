#!/usr/bin/env python3
"""Random downsampling with seeds: the standard way, applied to the raw reads.

Libraries: the three SUP v5.2 nanopore replicates per sample shown in Figure 3.
For each library, target mean depth D (5, 10, 15, 20, 30, 40, 60, 80, 100x over the amplicon inserts in the final
alignment) and seed s (1-5): every read of the raw input FASTQ (before any filtering) is kept with probability
fraction = D / (the library's mean depth in the reference run), drawing one uniform number per read from a random
generator seeded with s, in file order (as seqtk sample -s does: for one seed, the subsets of the depths are nested;
different seeds are independent draws). The whole pipeline then runs on the subset, so filtering, trimming and the
uneven amplification of the amplicons act as they would in a run that produced fewer reads.
Writes inputs/<D>x/s<seed>/<sample>/<run>/<lib>.fastq and tables/downsampling.csv. The input FASTQs are only read.
"""
import csv, gzip, os, random, sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = "/path/to/MARK_run"
T = f"{HERE}/input_tables"
DEPTHS = [int(a) for a in sys.argv[1:]] or [5, 10, 15, 20, 30, 40, 60, 80, 100]   # e.g. downsample_random.py 1 3 adds depths
SEEDS = [1, 2, 3, 4, 5]
RUNS = {"2800M": "MinION2023_SUPv5.2", "DNA007": "MinION2025_SUPv5.2", "NIST_B": "MinION2023_SUPv5.2",
        "NIST_C": "MinION2023_SUPv5.2"}
mean = {r["library"]: float(r["mean_depth"]) for r in csv.DictReader(open(f"{T}/lib_summary.csv"))}

rows = []
for sd, run in RUNS.items():
    for fn in sorted(os.listdir(f"{R}/inputs/{sd}/{run}")):
        lib = fn.rsplit(".fastq", 1)[0]
        frac = {d: min(1.0, d / mean[lib]) for d in DEPTHS}
        for s in SEEDS:
            rng = random.Random(s)
            outs = {}
            for d in DEPTHS:
                od = f"{HERE}/inputs/{d}x/s{s}/{sd}/{run}"; os.makedirs(od, exist_ok=True)
                outs[d] = open(f"{od}/{lib}.fastq", "w")
            n = 0; kept = {d: 0 for d in DEPTHS}
            with (gzip.open if fn.endswith(".gz") else open)(f"{R}/inputs/{sd}/{run}/{fn}", "rt") as fh:
                while True:
                    h = fh.readline()
                    if not h: break
                    rec = h + fh.readline() + fh.readline() + fh.readline(); n += 1; x = rng.random()
                    for d in DEPTHS:
                        if x < frac[d]: outs[d].write(rec); kept[d] += 1
            for f in outs.values(): f.close()
            for d in DEPTHS:
                rows.append(dict(sample=sd, run=run, library=lib, seed=s, target_depth=d, full_mean_depth=mean[lib],
                                 fraction=f"{frac[d]:.6g}", input_reads=n, kept_reads=kept[d]))
        print(f"{sd}/{lib}: {n:,} reads; seed 1 -> " +
              ", ".join(f"{d}x {r['kept_reads']}" for d in DEPTHS for r in rows[-len(DEPTHS) * len(SEEDS):][:len(DEPTHS)]
                        if r["target_depth"] == d), flush=True)
with open(f"{HERE}/tables/downsampling" + ("" if len(sys.argv) == 1 else "_" + "_".join(f"{d}x" for d in DEPTHS)) + ".csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
print("done")
