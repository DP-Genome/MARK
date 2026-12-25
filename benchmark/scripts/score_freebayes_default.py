#!/usr/bin/env python3
"""freebayes with default settings (run_freebayes_default.sh) scored like the caller comparison. Writes tables/freebayes_default.csv"""
import glob,os,re,sys
import pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from score_callers import C,EXP,sample,masked,recs
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); rows=[]
R={"QUAL>=20 (main)":lambda r:r["q"]>=20,"no QUAL limit":lambda r:True,"QUAL>60, DP>=10":lambda r:r["q"]>60 and r["dp"]>=10}
for st,v in [(s,v) for s,d in (("default","calls"),("default with -E -1","calls_-E-1")) for v in sorted(glob.glob(f"{C}/freebayes_default/{d}/*.vcf.gz"))]:
    l=os.path.basename(v)[:-7]; e=EXP[sample(l)]; rr=[r for r in recs(v) if r["alt"]]
    for n,f in R.items():
        g={r["k"] for r in rr if f(r)}; x=g-e
        rows.append(dict(settings=st,platform="Illumina" if re.search(r"_S\d+$",l) else "Nanopore",library=l,rule=n,called=len(g&e),expected=len(e),false_outside=sum(not masked(p) for p,_ in x),false_all=len(x),missed=";".join(f"{p}{b}" for p,b in sorted(e-g)),false_list=";".join(f"{p}{b}" for p,b in sorted(x)),qual_460=next((r["q"] for r in rr if r["k"]==(460,"C")),"")))
D=pd.DataFrame(rows); D.to_csv(f"{W}/tables/freebayes_default.csv",index=False); pd.set_option("display.width",250)
print(D.groupby(["settings","platform","rule"]).agg(libs=("library","size"),called=("called","sum"),expected=("expected","sum"),false_outside=("false_outside","sum"),false_all=("false_all","sum")))
print(D[(D.platform=="Illumina")&D.rule.str.contains("main")].to_string()); print(D[(D.missed!="")|(D.false_outside>0)].to_string())
