#!/usr/bin/env python3
"""Exact downsampling results: each Illumina variant position with exactly N reads that have a base at it.

Per library, depth N and variant position (scored in the run of the position's own round):
  read_depth   reads with a base at the position in the final BAM (samtools depth; must equal N)
  outcome      called (final SNP set) / seen, not called (raw freebayes VCF only) / not seen
  fb_dp, fb_ao freebayes DP and alternate-read count of the raw record at the position, if any
  indel_nearby a raw indel record within 3 bp (the evidence written as a length change instead)
Extra calls: SNP calls outside the profile, over all rounds of a library and depth.
Writes tables/outcomes.csv, tables/library_summary.csv, figures/EX1_called_vs_reads.png.
"""
import glob, os, subprocess, collections
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = f"{HERE}/input_tables"
ST = "samtools"
SD = {"2800M": "2800M", "DNA007": "DNA007", "NIST_B": "NIST B", "NIST_C": "NIST C"}
lin = lambda r: (r - 8284) % 16569 or 16569
calls = pd.read_csv(f"{T}/lib_calls.csv"); calls = calls[calls.vcf == "snps"]
expected = {s: set(map(tuple, calls[(calls["sample"] == s) & (calls.platform == "Illumina")][["rcrs_pos", "alt"]].values))
            for s in SD.values()}
fam = dict(zip(*[pd.read_csv(f"{T}/concordance_with_illumina_snps.csv")[c] for c in ("library", "family")]))
sel = pd.read_csv(f"{HERE}/tables/selection.csv")
round_of = {(r["sample"], r.rcrs_pos): r["round"] for _, r in sel.drop_duplicates(["sample", "rcrs_pos"]).iterrows()}

def vcf(p):
    if not os.path.exists(p): return []
    out = []
    for l in open(p):
        if l.startswith("#"): continue
        x = l.split("\t"); info = dict(kv.split("=", 1) for kv in x[7].split(";") if "=" in kv)
        out.append((int(x[1]), x[3], x[4], int(info.get("DP", 0)), info.get("AO", "")))
    return out

rows, extra = [], collections.defaultdict(set)
for run_dir in sorted(glob.glob(f"{HERE}/runs/*x/r*/*/MinION*")):
    dep, rk, sd, run = run_dir.split("/")[-4:]; N = int(dep[:-1]); k = int(rk[1:]); sample = SD[sd]
    for bam in sorted(glob.glob(f"{run_dir}/Final_Pipeline_Results/cleaned_bams/*_trimmed_sorted_cleaned.bam")):
        lib = os.path.basename(bam).replace("_trimmed_sorted_cleaned.bam", "")
        snps = {(p, a) for p, r, a, _, _ in vcf(f"{run_dir}/Final_Pipeline_Results/corrected_vcfs/{lib}_trimmed_snps_corrected.vcf")}
        raw = vcf(f"{run_dir}/vcfs/{lib}_trimmed_raw_corrected.vcf")
        extra[(dep, lib)] |= snps - expected[sample]
        for pos, alt in sorted(expected[sample]):
            if round_of[(sd, pos)] != k: continue
            lp = lin(pos)
            d = subprocess.run([ST, "depth", "-a", "-r", f"NC_012920.1_linearized:{lp}-{lp}", bam],
                               capture_output=True, text=True).stdout.split()
            rec = [r for r in raw if r[0] == pos and r[2] == alt]
            rows.append(dict(depth=N, sample=sample, family=fam[lib], library=lib, round=k, rcrs_pos=pos, alt=alt,
                             read_depth=int(d[2]) if len(d) > 2 else 0,
                             outcome="called" if (pos, alt) in snps else "seen, not called" if rec else "not seen",
                             fb_dp=rec[0][3] if rec else None, fb_ao=rec[0][4] if rec else None,
                             indel_nearby=any(abs(r[0] - pos) <= 3 and len(r[1]) != len(r[2]) for r in raw)))
out = pd.DataFrame(rows); out.to_csv(f"{HERE}/tables/outcomes.csv", index=False)
bad = out[out.read_depth != out.depth]
print("positions whose final-BAM depth differs from N:", len(bad))
if len(bad): print(bad[["depth", "library", "rcrs_pos", "read_depth"]].head(20).to_string())
ls = (out.groupby(["depth", "sample", "family", "library"]).outcome.apply(lambda x: (x == "called").sum())
      .rename("called").reset_index())
ls["expected"] = [len(expected[s]) for s in ls["sample"]]
ls["extra_calls"] = [len(extra[(f"{d}x", l)]) for d, l in zip(ls.depth, ls.library)]
ls["extra"] = [";".join(f"{p}{a}" for p, a in sorted(extra[(f"{d}x", l)])) for d, l in zip(ls.depth, ls.library)]
ls.to_csv(f"{HERE}/tables/library_summary.csv", index=False)
print(out.groupby(["depth", "outcome"]).size().unstack(fill_value=0).to_string())
print(ls.groupby("depth")[["called", "expected", "extra_calls"]].sum().to_string())

# EX1: share of the Illumina variants called against reads at the position, per sample and basecall model
FAMS = ["MinION 2023 · HAC v4.2", "MinION 2023 · SUP v4.2", "MinION 2023 · SUP v5.2",
        "MinION 2025 · SUP v4.3", "MinION 2025 · SUP v5.2", "MinION 2025 · HYP v5.0"]
FCOL = dict(zip(FAMS, ["#f4a582", "#e08030", "#b35806", "#92c5de", "#4393c3", "#053061"]))
plt.rcParams.update({"font.family": "Arial", "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 4, figsize=(10, 2.9), sharey=True)
for ax, s in zip(axes, ["2800M", "DNA007", "NIST B", "NIST C"]):
    g = out[out["sample"] == s]
    for f in FAMS:
        h = g[g.family == f]
        if h.empty: continue
        pct = h.groupby("depth").outcome.apply(lambda x: 100 * (x == "called").mean())
        ax.plot(pct.index, pct.values, "-o", color=FCOL[f], lw=1.1, ms=3)
    ax.set_xticks(sorted(out.depth.unique())); ax.set_ylim(-5, 105); ax.grid(axis="y", color="#d9d9d9", lw=0.5)
    ax.axvline(10, color="#222222", lw=0.6, ls=(0, (3, 2)))
    ax.set_title({"DNA007": "DNA 007", "2800M": "Promega 2800M"}.get(s, s), fontsize=8, fontweight="bold", loc="left")
    ax.set_xlabel("reads with a base at the position")
axes[0].set_ylabel("Illumina variants called (%)")
fig.legend(handles=[Line2D([], [], color=FCOL[f], marker="o", lw=1.1, ms=3, label=f) for f in FAMS], loc="lower center",
           bbox_to_anchor=(0.5, -0.12), ncol=6, frameon=False, fontsize=6.6)
fig.suptitle("Exact downsampling: variants called with exactly N reads at each variant position (dashed: MIN_DEPTH 10)",
             x=0.01, ha="left", fontsize=8.5, fontweight="bold", y=1.03)
fig.savefig(f"{HERE}/figures/EX1_called_vs_reads.png", dpi=400, bbox_inches="tight")
print("figure written")
