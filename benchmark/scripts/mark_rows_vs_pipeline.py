#!/usr/bin/env python3
"""Do the MARK rows of the downsampled comparison (freebayes calls with MARK's cut-offs) equal the final calls of full pipeline runs on
the same reads? usage: mark_rows_vs_pipeline.py <runs folder: <depth>x/s<seed>/.../vcfs/*_trimmed_snps_corrected.vcf> <out.csv>"""
import glob,os,re,sys
import pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from score_callers import EXP,sample,masked
D=pd.read_csv(f"{W}/tables/callers_ds_library.csv",keep_default_na=False); D=D[D.caller=="MARK"]; rows=[]
for r in D.itertuples():
    v=glob.glob(f"{sys.argv[1]}/{r.depth}x/s{r.seed}/*/*/vcfs/{r.library}_trimmed_snps_corrected.vcf")
    if len(v)!=1: rows.append(dict(depth=r.depth,seed=r.seed,library=r.library,found=len(v))); continue
    got={(int(x[1]),x[4]) for x in (l.split("\t") for l in open(v[0]) if l[0]!="#") if len(x[3])==len(x[4])==1}
    e=EXP[sample(r.library)]; m=";".join(f"{p}{b}" for p,b in sorted(e-got)); f=";".join(f"{p}{b}" for p,b in sorted(got-e))
    rows.append(dict(depth=r.depth,seed=r.seed,library=r.library,found=1,rows_called=r.called,pipe_called=len(got&e),expected=len(e),rows_false=r.false_unmasked,pipe_false=sum(not masked(p) for p,b in got-e),same=m==r.missed and f==r.false_list,pipe_missed=m,rows_missed=r.missed,pipe_false_list=f,rows_false_list=r.false_list))
T=pd.DataFrame(rows)
T.drop(columns="found").rename(columns={"depth":"mean_depth","seed":"draw","rows_called":"called_MARK_rows","pipe_called":"called_full_pipeline","rows_false":"false_calls_MARK_rows","pipe_false":"false_calls_full_pipeline","same":"identical","pipe_missed":"missed_full_pipeline","rows_missed":"missed_MARK_rows","pipe_false_list":"other_calls_full_pipeline","rows_false_list":"other_calls_MARK_rows"}).to_csv(sys.argv[2],index=False)
print("libraries",len(T),"with a run",(T.found==1).sum()); T=T[T.found==1]
print(T.groupby("depth")[["rows_called","pipe_called","expected","rows_false","pipe_false","same"]].sum()); print(T[T.same==False].to_string())
