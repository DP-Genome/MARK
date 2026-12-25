#!/usr/bin/env python3
"""Per-amplicon downsampling with exactly N reads at each variant position in the final BAM (Figure 3 libraries).

Only reads that align once in the reference run's final
alignment and cover their amplicon's whole insert, taken per amplicon in md5(read ID) order, N per amplicon.
The amplicons that hold a scored variant position are filled differently: their full-insert reads (from both
amplicons where the position lies in an overlap) are taken in md5 order until exactly N of them have a base aligned
at the position (any base, any quality: what samtools depth counts in the final BAM). Reads met on the way with a
deletion there are kept, as they come in the sample, so such an amplicon can hold more than N reads.
Positions that share an amplicon cannot all be held at N in one run, so a sample's positions are split into rounds
(no shared amplicon), one pipeline run per round; every other amplicon has N reads in every run.
Libraries: the three SUP v5.2 replicates per sample shown in Figure 3. Depths: 3, 10, 15, 20, 25, 30.
Writes inputs/<N>x/r<k>/<sample>/<run>/<lib>.fastq and tables/selection.csv.
"""
import collections, csv, gzip, hashlib, os, sys
import pandas as pd, pysam

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = "/path/to/MARK_run"
T = f"{HERE}/input_tables"
BED = f"{HERE}/../CRM_Nested_inserts.bed"
DEPTHS = [int(a) for a in sys.argv[1:]] or [3, 10, 15, 20, 25, 30]
RUNS = {"2800M": "MinION2023_SUPv5.2", "DNA007": "MinION2025_SUPv5.2", "NIST_B": "MinION2023_SUPv5.2",
        "NIST_C": "MinION2023_SUPv5.2"}
CONTIG = "NC_012920.1_linearized"
lin = lambda r: (r - 8284) % 16569 or 16569
INS = {l.split()[3].replace("_insert", ""): (int(l.split()[1]), int(l.split()[2]))
       for l in open(BED) if not l.startswith("#") and l.strip()}
SD = {"2800M": "2800M", "DNA007": "DNA007", "NIST B": "NIST_B", "NIST C": "NIST_C"}
u = lambda rid: hashlib.md5(rid.encode()).hexdigest()

calls = pd.read_csv(f"{T}/lib_calls.csv"); calls = calls[(calls.vcf == "snps") & (calls.platform == "Illumina")]
ROUNDS, AMPS = {}, {}
for s, g in calls.groupby("sample"):
    pos = sorted(set(g.rcrs_pos)); amps = {p: {a for a, (x, y) in INS.items() if x < lin(p) <= y} for p in pos}
    rounds = []
    for p in pos:
        for r in rounds:
            if all(not (amps[p] & amps[q]) for q in r): r.append(p); break
        else: rounds.append([p])
    ROUNDS[SD[s]] = rounds; AMPS[SD[s]] = amps

rows = []
for sd, rounds in ROUNDS.items():
    run = RUNS[sd]
    for fn in sorted(os.listdir(f"{R}/inputs/{sd}/{run}")):
        lib = fn.rsplit(".fastq", 1)[0]
        bam = pysam.AlignmentFile(f"{R}/{sd}/{run}/Final_Pipeline_Results/cleaned_bams/{lib}_trimmed_sorted_cleaned.bam")
        seen, full = collections.Counter(), {}                 # full-insert reads: read ID -> (amplicon, alignment)
        for a in bam.fetch(CONTIG):
            rid = a.query_name.rsplit("_Amp", 1)[0]; seen[rid] += 1
            if a.is_secondary or a.is_supplementary: seen[rid] += 1; continue
            amp = "Amp" + a.query_name.rsplit("_Amp", 1)[1]; s0, e0 = INS[amp]
            if a.reference_start <= s0 and a.reference_end >= e0: full[rid] = (amp, a)
        per_amp = collections.defaultdict(list)
        for rid, (amp, a) in full.items():
            if seen[rid] == 1: per_amp[amp].append(rid)
        for amp in per_amp: per_amp[amp].sort(key=u)
        def state_at(rid, lp):                                  # "base" / "del" at 0-based linear position lp
            a = full[rid][1]
            for qp, rp in a.get_aligned_pairs():
                if rp == lp: return "base" if qp is not None else "del"
            return "del"
        keep = {}
        for k, rpos in enumerate(rounds, 1):
            held = set().union(*(AMPS[sd][p] for p in rpos))   # amplicons filled to hold a variant at N
            for N in DEPTHS:
                names = set()
                for amp in INS:
                    if amp not in held: names |= set(per_amp[amp][:N])
                for p in rpos:
                    lp = lin(p) - 1
                    cand = sorted((rid for amp in AMPS[sd][p] for rid in per_amp[amp]), key=u)
                    got = dele = 0
                    for rid in cand:
                        if got == N: break
                        names.add(rid)
                        if state_at(rid, lp) == "base": got += 1
                        else: dele += 1
                    rows.append(dict(sample=sd, run=run, library=lib, round=k, rcrs_pos=p, target=N,
                                     reads_with_base=got, reads_with_deletion=dele))
                keep[(N, k)] = names
        want = collections.defaultdict(list)
        for key, ids in keep.items():
            for rid in ids: want[rid].append(key)
        outs = {}
        for (N, k) in keep:
            od = f"{HERE}/inputs/{N}x/r{k}/{sd}/{run}"; os.makedirs(od, exist_ok=True)
            outs[(N, k)] = open(f"{od}/{lib}.fastq", "w")
        with (gzip.open if fn.endswith(".gz") else open)(f"{R}/inputs/{sd}/{run}/{fn}", "rt") as fh:
            while True:
                h = fh.readline()
                if not h: break
                rec = h + fh.readline() + fh.readline() + fh.readline(); rid = h[1:].split()[0]
                for key in want.get(rid, ()): outs[key].write(rec)
        for f in outs.values(): f.close()
        short = [r for r in rows if r["library"] == lib and r["reads_with_base"] < r["target"]]
        print(f"{sd}/{run}/{lib}: {len(rounds)} rounds" + (f"  SHORT {len(short)}" if short else ""), flush=True)
with open(f"{HERE}/tables/selection.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
print("done")
