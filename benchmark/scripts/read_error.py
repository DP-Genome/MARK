#!/usr/bin/env python3
"""Nanopore read error rate per library: all positions, and outside homopolymer regions/excluded sites, each with the
control's own variants (SNVs, indels, listed C-tract length changes, >=2% minor alleles are NOT removed) left out.
20,000 reads drawn at random (seed 1) from the whole initial BAM (all ten amplicons). All reads if fewer. usage: read_error.py <sample> <run> <lib>"""
import sys,random,pysam
R="/path/to/MARK_run"
s,run,lib=sys.argv[1:4]
rc=lambda l:(l+8284)%16569 or 16569      # 1-based linear -> rCRS
ref=pysam.FastaFile(f"{R}/pipeline/linearized_mtdna.fasta"); ref=ref.fetch(ref.references[0]).upper()
hp=set()
for l in open(f"{R}/pipeline/linearized_regions.bed"):
    x=l.split()
    if len(x)>=4: hp|=set(range(int(x[1])+1,int(x[2])+1))
hp|={7898,7899,8595}
ILL={"2800M":"1_2800M_S5","NIST_B":"9_NIST_B_S4","NIST_C":"8_NIST_C_S7"}
# own variants: MARK's SNVs of this library's own sample (all callers agree on them) + expected indels
import glob
var={}
for f in glob.glob(f"{R}/{s}/Illumina*/*/*_trimmed_snps.vcf"):
    for l in open(f):
        if l[0]!="#": x=l.split("\t"); var[int(x[1])]=x[4]
lin=lambda p:(p-8284-1)%16569+1
deld={"NIST_B":[249,290,291],"NIST_C":[523,524]}.get(s,[])
# deletions can be placed anywhere in the repeat: skip the whole repeat (NIST C 514-524 CA repeat; NIST B 248-249, 286-291)
skip=set()
if s=="NIST_B": skip={lin(p) for p in list(range(247,251))+list(range(285,293))}
if s=="NIST_C": skip={lin(p) for p in range(513,526)}
tot={k:[0,0] for k in("asis","own","nohp")}; types=[0,0,0]; n=0
bam=f"{R}/{s}/{run}/{lib}/{lib}_initial_sorted.bam"
N=sum(1 for a in pysam.AlignmentFile(bam).fetch(until_eof=True) if not(a.is_unmapped or a.is_secondary or a.is_supplementary))
pick=set(random.Random(1).sample(range(N),min(N,20000))); j=-1
for a in pysam.AlignmentFile(bam).fetch(until_eof=True):
    if a.is_unmapped or a.is_secondary or a.is_supplementary: continue
    j+=1
    if j not in pick: continue
    q=a.query_sequence; r=a.reference_start; i=0
    for op,m in a.cigartuples:
        if op in(0,7,8):
            for k in range(m):
                p=r+k+1; b=q[i+k]; e=b!=ref[r+k]
                tot["asis"][0]+=e; tot["asis"][1]+=1
                if p in skip: continue
                e2=(b!=var[p]) if p in var else e
                tot["own"][0]+=e2; tot["own"][1]+=1
                if p in hp: continue
                tot["nohp"][0]+=e2; tot["nohp"][1]+=1; types[0]+=e2
            r+=m;i+=m
        elif op==1:
            p=r; tot["asis"][0]+=m;tot["asis"][1]+=m; i+=m
            if p in skip: continue
            tot["own"][0]+=m;tot["own"][1]+=m
            if p in hp or p+1 in hp: continue
            tot["nohp"][0]+=m;tot["nohp"][1]+=m;types[1]+=m
        elif op==2:
            for k in range(m):
                p=r+k+1; tot["asis"][0]+=1;tot["asis"][1]+=1
                if p in skip: continue
                tot["own"][0]+=1;tot["own"][1]+=1
                if p in hp: continue
                tot["nohp"][0]+=1;tot["nohp"][1]+=1;types[2]+=1
            r+=m
        elif op==4:i+=m
    n+=1
f=lambda k:round(100*tot[k][0]/tot[k][1],3)
print(s,run,lib,n,f("asis"),f("own"),f("nohp"),*[round(100*t/tot["nohp"][1],3) for t in types],sep="\t",flush=True)
