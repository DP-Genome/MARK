#!/usr/bin/env python3
"""Variant callers on 18 nanopore + 6 Illumina libraries and on the
downsampled nanopore reads, with the main cut-offs and with alternatives. Writes tables/callers18_{library,variants,cutoffs}.csv, callers_ds_cutoffs.csv"""
import glob,os,re,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
C="/path/to/caller_comparison"
BT="bcftools";REF=f"{W}/../linearized_mtdna.fasta"
rc=lambda l:(l+8284)%16569 or 16569
EXP={"2800M":"152C 263G 477C 16519C","DNA007":"73G 152C 199C 204C 207A 250C 263G 460C 16129A 16223T 16391A 16519C","NIST_B":"73G 263G 489C 16153A 16223T 16298C 16325C 16327T","NIST_C":"73G 146C 263G 16189C 16217C 16247G 16261T 16519C"}
EXP={k:{(int(v[:-1]),v[-1]) for v in x.split()} for k,x in EXP.items()}
HP=[(rc(int(l.split()[1])+1),rc(int(l.split()[2]))) for l in open(f"{W}/../linearized_regions.bed") if len(l.split())>=4]
masked=lambda p:p in(310,16182,16183) or any(a<=p<=b for a,b in HP)
def sample(l):
    m=re.search(r"barcode(\d+)",l)
    if m:
        b=int(m[1]); return {1:"NIST_C",2:"2800M",3:"NIST_B",6:"2800M",7:"DNA007",8:"NIST_C"}[(b+2)//3]
    return "2800M" if "2800M" in l else "DNA007" if "DNA007" in l else "NIST_C" if "NIST_C" in l else "NIST_B"
def recs(v):
    o=subprocess.run(f"{BT} norm -m -any --atomize -f {REF} {v} 2>/dev/null | {BT} norm -m -any 2>/dev/null",shell=True,capture_output=True,text=True).stdout
    out=[]
    for l in o.splitlines():
        if l[0]=="#":continue
        x=l.split("\t")
        if len(x[3])!=1 or len(x[4])!=1 or x[4]=="*":continue
        info=dict(k.split("=",1) for k in x[7].split(";") if "=" in k)
        f=dict(zip(x[8].split(":"),x[9].split(":"))) if len(x)>9 else {}
        af=(f.get("AF") or f.get("VAF") or info.get("AF") or "0").split(",")[0]; af=0. if af in(".","") else float(af)
        gt=f.get("GT","");alt=any(a not in("0",".") for a in re.split(r"[/|]",gt)) if gt else False
        dp=info.get("DP") or f.get("DP") or 0
        out.append(dict(k=(rc(int(x[1])),x[4]),q=float(x[5]) if x[5]!="." else 0.,flt=x[6] in("PASS","."),af=af,alt=alt,dp=int(dp) if str(dp).isdigit() else 0))
    return out
GEN=("freebayes","bcftools","gatk_hc");AFC=("mutect2","mutserve","lofreq");NN=("deepvariant","clair3","clair3_v2")
RULES={**{c:{"main: QUAL>=20":lambda r:r["alt"] and r["q"]>=20,"no QUAL limit":lambda r:r["alt"],"QUAL>=30":lambda r:r["alt"] and r["q"]>=30,"QUAL>60":lambda r:r["alt"] and r["q"]>60,"QUAL>60 and DP>=10":lambda r:r["alt"] and r["q"]>60 and r["dp"]>=10} for c in GEN},
 **{c:{"main: PASS, AF>=0.5":lambda r:r["flt"] and r["af"]>=.5,"PASS, AF>=0.3":lambda r:r["flt"] and r["af"]>=.3,"PASS, AF>=0.7":lambda r:r["flt"] and r["af"]>=.7,"PASS, AF>=0.9":lambda r:r["flt"] and r["af"]>=.9,"any filter, AF>=0.5":lambda r:r["af"]>=.5} for c in AFC},
 **{c:{"main: PASS":lambda r:r["flt"] and r["alt"],"any filter, variant genotype":lambda r:r["alt"],"PASS, QUAL>=10":lambda r:r["flt"] and r["alt"] and r["q"]>=10,"PASS, QUAL>=20":lambda r:r["flt"] and r["alt"] and r["q"]>=20} for c in NN}}
def markf(r):return r["alt"] and r["q"]>60 and r["dp"]>=10 and r["k"][0] not in(310,16182,16183)
RULES["MARK"]={"main: DP>=10, QUAL>60":markf}
def job(a):
    c,v,d,s=a;lib=os.path.basename(v)[:-7];return c,lib,d,s,recs(v)
def run(dirs):
    J=[(c,v,d,s) for root,d,s in dirs for c in GEN+AFC+NN for v in glob.glob(f"{root}/{c}/*.vcf.gz") if not v.endswith((".raw.vcf.gz",".unfiltered.vcf.gz",".filtered.vcf.gz"))]
    rows=[];pv=[]
    with ThreadPoolExecutor(8) as ex:
        for c,lib,d,s,rr in ex.map(job,J):
            smp=sample(lib);e=EXP[smp];pl="Illumina" if re.search(r"_S\d+$",lib) else "Nanopore"
            for cc in ([c,"MARK"] if c=="freebayes" else [c]):
                for n,f in RULES[cc].items():
                    got={r["k"] for r in rr if f(r)};x=got-e
                    rows.append(dict(depth=d,seed=s,caller=cc,rule=n,platform=pl,sample=smp,library=lib,called=len(got&e),expected=len(e),complete=got>=e,false_all=len(x),false_unmasked=sum(not masked(k[0]) for k in x),false_list=";".join(f"{p}{b}" for p,b in sorted(x)),missed=";".join(f"{p}{b}" for p,b in sorted(e-got))))
                    if n.startswith("main"):
                        for k in e: pv.append(dict(depth=d,seed=s,caller=cc,platform=pl,sample=smp,library=lib,pos=k[0],alt=k[1],called=k in got))
    return pd.DataFrame(rows),pd.DataFrame(pv)
if __name__=="__main__":
    pd.set_option("display.width",220)
    d,pv=run([(f"{C}/calls/full",0,0)])
    d.to_csv(f"{W}/tables/callers18_library.csv",index=False);pv.to_csv(f"{W}/tables/callers18_variants.csv",index=False)
    g=d.groupby(["platform","caller","rule"]).agg(libs=("library","size"),called=("called","sum"),expected=("expected","sum"),complete=("complete","sum"),false_out=("false_unmasked","sum"),false_all=("false_all","sum"),missed=("missed",lambda x:pd.Series(";".join(i for i in x if i).split(";")).value_counts().to_dict()))
    print(g.to_string());g.to_csv(f"{W}/tables/callers18_cutoffs.csv")
    print(d[(d.false_unmasked>0)&d.rule.str.startswith("main")][["caller","library","false_list"]].to_string())
    ds=[(p,int(p.split("/")[-1].split("x_s")[0]),int(p.split("x_s")[1])) for p in glob.glob(f"{C}/calls/ds/*x_s*")]
    d,pv=run(ds);d.to_csv(f"{W}/tables/callers_ds_library.csv",index=False)
    g=d.groupby(["caller","rule","depth"]).agg(called=("called","sum"),e=("expected","sum"),f=("false_unmasked","sum"),comp=("complete","mean"));g["pct"]=(100*g.called/g.e).round(1)
    print(g.pct.unstack().to_string());print(g.f.unstack().to_string());g.to_csv(f"{W}/tables/callers_ds_cutoffs.csv")
