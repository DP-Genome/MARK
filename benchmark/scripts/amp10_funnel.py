#!/usr/bin/env python3
"""Amplicon 10 (and all amplicons) on Illumina: raw whole-product read pairs followed by name through the MARK-I v1.7
reference run. usage: amp10_funnel.py <lib> <sample>   -> tables/funnel_<lib>.csv"""
import gzip, os, re, sys, pandas as pd, pysam
R="/path/to/MARK_run"
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
lib,s=sys.argv[1:3]
raw=f"/path/to/raw_pairs/{lib}_raw_pairs.tsv.gz"   # one row per raw read pair: name, amplicon ("none" if the primers do not match one)
p=f"{R}/{s}/"+("Illumina_2026_NextSeq" if s=="DNA007" else "Illumina_2025_NextSeq")+f"/{lib}/{lib}"
strip=lambda n: re.sub(r"_Amp\d+.*$","",n)
d=pd.read_csv(raw,sep="\t",usecols=["name","amplicon"]); d=d[d.amplicon!="none"]
want=set(d.name)
def names(f):
    o=set()
    with gzip.open(f,"rt") as h:
        for i,l in enumerate(h):
            if i%4==0:
                n=strip(l[1:].split()[0])
                if n in want:o.add(n)
    return o
m1=names(p+"_merged.fastq.gz");un=names(p+"_unmerged_R1.fastq.gz");ex=names(p+"_merged_exact.fastq.gz")
fin={strip(r.query_name) for r in pysam.AlignmentFile(p+"_trimmed_sorted.bam").fetch(until_eof=True) if not(r.is_unmapped or r.is_secondary or r.is_supplementary)}
d["passed"]=d.name.isin(m1|un|ex);d["merged1"]=d.name.isin(m1);d["merged_or_checked"]=d.name.isin(m1|ex);d["exact"]=d.name.isin(ex);d["final"]=d.name.isin(fin)
g=d.groupby("amplicon").agg(raw=("name","size"),passed=("passed","sum"),merged1=("merged1","sum"),merged_any=("merged_or_checked","sum"),primer_checked=("exact","sum"),final=("final","sum")).reset_index()
g.insert(0,"library",lib);g.to_csv(f"{W}/tables/funnel_{lib}.csv",index=False)
print(g.to_string(index=False))
