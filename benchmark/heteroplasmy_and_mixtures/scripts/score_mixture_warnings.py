#!/usr/bin/env python3
"""True share of the second sample, measured the way the mixture check measures it.
For every mixture and every pair of positions where the two samples differ that lie in the same
amplicon: among the reads of the final alignment that cover both positions (base and mapping quality >= 20, as the
check), the share whose name carries the MIN. tag (reads from the second sample). The mixture's true share is the
highest such share over pairs covered by >= 50 reads (the check's minimum). Expected warning: true share >= 2%.
Writes tables/mixture_warnings.csv (one row per mixture) and tables/mixture_warnings_pairs.csv (every pair)."""
import glob, itertools, os, pandas as pd, pysam, concurrent.futures as cf
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INS = [(7728, 7842, "Amp1"), (7831, 7941, "Amp2"), (7938, 8124, "Amp3"), (8102, 8202, "Amp4"), (8189, 8315, "Amp5"),
       (8270, 8437, "Amp6"), (8420, 8542, "Amp7"), (8530, 8649, "Amp8"), (8626, 8721, "Amp9"), (8713, 8877, "Amp10")]
lin = lambda r: (r - 8284) % 16569
sites = pd.read_csv(f"{B}/tables/contamination_sites.csv")
def one(args):
    plat, mix = args
    pos = sorted(set(sites[(sites.platform == plat) & (sites.mixture == mix)].rcrs_pos))
    if "DNA007" in mix and 460 not in pos: pos.append(460)
    bam = [g for g in glob.glob(f"{B}/runs_contamination/{plat}/*/*/*_trimmed_sorted.bam") if os.path.basename(os.path.dirname(g)) in (mix, mix + "_S1")]
    assert len(bam) == 1, (mix, bam); bam = bam[0]
    want = {lin(p): p for p in pos}; span = {}
    for a in pysam.AlignmentFile(bam).fetch(until_eof=True):
        if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality < 20: continue
        q = a.query_qualities; have = [want[rp + 1] for qp, rp in a.get_aligned_pairs(matches_only=True) if rp + 1 in want and q[qp] >= 20]
        minor = a.query_name.startswith("MIN.")
        for i, j in itertools.combinations(sorted(have), 2):
            t = span.setdefault((i, j), [0, 0]); t[0] += 1; t[1] += minor
    rows = []
    for (i, j), (n, m) in span.items():
        amp = [nm for a_, b_, nm in INS if a_ < lin(i) <= b_ and a_ < lin(j) <= b_]
        if amp: rows.append(dict(platform=plat, mixture=mix, pos1=i, pos2=j, amplicon=amp[0], reads=n, minor_reads=m, share=m / n))
    return rows
mixes = [(p, m) for p, m in sites[["platform", "mixture"]].drop_duplicates().itertuples(index=False)]
with cf.ThreadPoolExecutor(4) as ex: allrows = [r for rs in ex.map(one, mixes) for r in rs]
P = pd.DataFrame(allrows); P.to_csv(f"{B}/tables/mixture_warnings_pairs.csv", index=False)
ok = P[P.reads >= 50]; best = ok.loc[ok.groupby(["platform", "mixture"]).share.idxmax()]
c = pd.read_csv(f"{B}/tables/contamination_check.csv")
d = c.merge(best[["platform", "mixture", "share", "amplicon", "reads", "minor_reads"]], on=["platform", "mixture"], how="left")
d["true_share"] = d.share.fillna(0.0); d["alone"] = d.mixture.str.endswith("-alone")
d.loc[d.alone, "true_share"] = 0.0
d["expected"] = ~d.alone & (d.true_share >= 0.02); d["detected"] = d.flagged
d["level"] = d.mixture.str.rsplit("-", n=1).str[1].str.replace("p", ".")
d.drop(columns=["share"]).to_csv(f"{B}/tables/mixture_warnings.csv", index=False)
print(pd.crosstab([d.platform, d.expected], d.detected))
print(d[d.expected != d.detected][["platform", "mixture", "true_share", "amplicon", "reads", "minor_reads", "est_share", "amplicons"]].to_string())
