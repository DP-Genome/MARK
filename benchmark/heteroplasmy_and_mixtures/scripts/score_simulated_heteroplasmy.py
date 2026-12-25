#!/usr/bin/env python3
"""Score the simulated heteroplasmies. For each library (sample x platform) and setting (runs dir), at each of the ten
positions: the planned level, the true share (second base / all bases at that position, counted from the final
alignment, base and mapping quality >= 20, as MARK's BASEQ_MIN/MAPQ_MIN), and whether MARK's heteroplasmy report
(<lib>_trimmed_heteroplasmy.vcf) lists it, with its fraction. Also lists every other heteroplasmy reported outside
homopolymer regions and excluded sites, and the mixture-check result.
usage: score_simulated_heteroplasmy.py <runs dir>   -> tables/simulated_heteroplasmy.csv, simulated_heteroplasmy_other_calls.csv and simulated_heteroplasmy_warnings.csv"""
import glob, os, sys, pysam, pandas as pd
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RUNS = sys.argv[1]
real = lambda lin: (lin + 8284) % 16569 or 16569
sites, other, mix = [], [], []
for P in ("ONT", "ILMN"):
    for H_ in sorted(glob.glob(f"{RUNS}/*/{P}")):
        setting = H_.split("/")[-2]
        for d in sorted(glob.glob(f"{H_}/*-spike*/")):
            lib = os.path.basename(d.rstrip("/")); s = lib.split("-")[0]
            des = pd.read_csv(f"{H}/design/{P}/{s}-spike.design.tsv", sep="\t")
            bam = pysam.AlignmentFile(glob.glob(f"{d}/*_trimmed_sorted.bam")[0]); chrom = bam.references[0]
            rep = {}
            for l in open(glob.glob(f"{d}/*_trimmed_heteroplasmy.vcf")[0]):
                if l.startswith("#"): continue
                x = l.split("\t"); info = dict(kv.split("=", 1) for kv in x[7].split(";") if "=" in kv)
                rep[(int(x[1]), x[3], x[4])] = (float(info["HET_AF"]), info.get("RegionType", ""))
            spiked = set()
            for r in des.itertuples():
                cov = bam.count_coverage(chrom, r.lin_pos - 1, r.lin_pos, quality_threshold=20,
                                         read_callback=lambda a: a.mapping_quality >= 20 and not (a.is_secondary or a.is_supplementary))
                n = sum(c[0] for c in cov); k = cov["ACGT".index(r.alt)][0]
                hit = rep.get((r.lin_pos, r.ref, r.alt)); spiked.add((r.lin_pos, r.ref, r.alt))
                sites.append(dict(setting=setting, platform=P, sample=s, amplicon=r.amplicon, rcrs=r.rcrs, change=f"{r.ref}>{r.alt}",
                                  level=r.level, true_fraction=k / n if n else 0, depth=n, reported=hit is not None,
                                  reported_fraction=hit[0] if hit else None))
            for (p, ref, alt), (af, rt) in rep.items():
                if (p, ref, alt) not in spiked:
                    other.append(dict(setting=setting, platform=P, sample=s, rcrs=real(p), ref=ref, alt=alt, fraction=af, region=rt))
            mt = glob.glob(f"{d}/*_mixture_check.tsv")
            flag = open(mt[0]).readline() if mt else ""
            mix.append(dict(setting=setting, platform=P, sample=s, mixture_warning="EVIDENCE" in flag))
pd.DataFrame(sites).to_csv(f"{H}/tables/simulated_heteroplasmy.csv", index=False)
pd.DataFrame(other).to_csv(f"{H}/tables/simulated_heteroplasmy_other_calls.csv", index=False)
pd.DataFrame(mix).to_csv(f"{H}/tables/simulated_heteroplasmy_warnings.csv", index=False)
d = pd.DataFrame(sites); d["thr"] = d.setting.map({"het05": .05, "het02": .02, "het10": .10})
d["expected"] = d.true_fraction >= d.thr
print(pd.crosstab([d.setting, d.platform, d.expected], d.reported))
print(d[d.expected != d.reported][["setting", "platform", "sample", "rcrs", "level", "true_fraction", "reported_fraction"]].to_string())
o = pd.DataFrame(other); print("other (outside regions):", len(o[o.region == ""]) if len(o) else 0); print(pd.DataFrame(mix).mixture_warning.value_counts())
