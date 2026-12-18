"""Per-species changes with the original case set held fixed. Primary forest
at Paracou is a nested, lower-effort subset of the original survey."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import numpy as np
import pandas as pd
from check_eight import source,convolve,neg,expected,cell
HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
PRE=HERE.parent/"results"
IN=HERE/"inputs"
N=49152
def save(rows,file):
    frame=pd.DataFrame(rows)
    frame.to_csv(OUT/(file+".csv"),float_format="%.11g",index=False,lineterminator="\n")
    return frame
def eight():
    v=pd.read_csv(OUT/"support.csv")
    return v.assign(case=np.arange(1,len(v)+1))

def inspect(panels):
    pc=pd.read_csv(IN/"paracou.csv").set_index("species")
    zero=pd.read_csv(IN/"zeros.csv")
    s=eight()
    seen=set()
    rows=[]
    for r in s.itertuples():
        for (f,j),g in sorted(panels.items()):
            if r.high not in g or r.low not in g:continue
            assert f in [r.target]+r.donors.split("|")
            for role,k in [("high",r.high),("low",r.low)]:
                u,l,e,flag=g[k]
                if flag:
                    z=zero[(zero.species==k)&(zero.forest==f)]
                    assert len(z)==1 and z.iloc[0].lower==l and z.iloc[0].upper==u==0
                    seen.add((f,k))
                rows.append(dict(case=r.case,role=role,species=k,site=f,panel=j,target=int(f==r.target),
                            upper=u,lower=l,r=e,share=100*u/(u+e*l),archive_flag=flag,zero_checked=int(flag)))
    assert seen==set(zip(zero.forest,zero.species))
    v=pd.DataFrame(rows)
    v["uses"]=v.groupby(["species","panel"]).case.transform("nunique")
    save(v,"cells")
    print("Unique cells",len(v.drop_duplicates(["species","panel"])),"of",len(v),"focal species",v.species.nunique())
    q=pc.copy()
    q["lower_p"]=pc.loc[:,"ground_dry":"ground_treefall"].sum(axis=1)
    q["upper_p"]=pc.upper_treefall+pc.upper_swamp
    q["lower_m"]=pc.loc[:,"ground_clearing":"ground_puddle"].sum(axis=1)
    q["upper_m"]=pc.upper_road
    for k,row in q.iterrows():
        u,l,e,_=next(g[k] for (f,j),g in panels.items() if f=="Paracou")
        assert u==row.upper_p+row.upper_m and l==row.lower_p+row.lower_m and abs(e-2722/24957)<1.e-9
    for tag,e in [("p",772/18625),("m",1950/6332)]:
        u,l=q["upper_"+tag],q["lower_"+tag]
        q["share_"+tag]=100*u/(u+e*l)
    save(q.reset_index(),"paracou")
    return q

def variant(g,s,f,mode,pc):
    u,l,e,flag=g[s]
    if f=="Paracou":
        p=pc.loc[s]
        if mode in ("primary","primary_harp","primary_no_min","modified"):
            primary=mode!="modified"
            u,l=(p.upper_p,p.lower_p) if primary else (p.upper_m,p.lower_m)
            e=772/18625 if primary else 1950/6332
            if mode=="primary_harp":l-=p.ground_harp_included
        elif mode=="no_vismia" and pd.notna(p.vismia_subset):
            l-=p.vismia_subset
        elif mode=="nets":
            l-=p.ground_harp_included
    if mode=="r1":e=1.
    if f=="Guaribas_SEMA3" and mode in ("gu_5_7","gu_1"):e=5/7 if mode=="gu_5_7" else 1.
    return (int(u),int(l),e,flag)

def summary(r,panels,pc,mode,donors):
    t=r.target
    by=defaultdict(list)
    for (f,j),g in sorted(panels.items()):
        if f not in [t]+donors or r.high not in g or r.low not in g:continue
        h,l=[variant(g,s,f,mode,pc) for s in [r.high,r.low]]
        if min(sum(h[:2]),sum(l[:2]))<(1 if mode=="primary_no_min" else 5):continue
        by[f].append((h,l))
    d=sorted(set(by)-{t})
    meta=dict(case=r.case,mode=mode,donors="|".join(d),target=t,n_donors=len(d))
    if t not in by or not d:return meta
    def terms(keys,i):
        return [(g[i],F(1,len(keys)*len(by[f]))) for f in keys for g in by[f]]
    A,B=terms(d,0),terms(d,1)
    H,L=terms([t],0),terms([t],1)
    a,b=convolve(B+neg(A),N,.5),convolve(H+neg(L),N,.5)
    hgap=expected(A)-expected(B)
    tgap=expected(H)-expected(L)
    return dict(**meta,source_high=expected(A),source_low=expected(B),target_high=expected(H),target_low=expected(L),
                change_high=expected(H)-expected(A),change_low=expected(L)-expected(B),history_gap=hgap,target_gap=tgap,
                reverse=int(hgap<0 and tgap>0),joint=a[0]*b[0],grid_lo=a[1]*b[1],grid_hi=a[2]*b[2])

def main():
    _,panels=source(HERE)
    pc=inspect(panels)
    z=eight()
    records=[]
    many=[]
    for r in z.itertuples():
        donors=r.donors.split("|")
        for mode in ["original","primary","primary_harp","primary_no_min","modified","no_vismia","nets","r1","gu_5_7","gu_1"]:
            results=summary(r,panels,pc,mode,donors)
            if mode=="original":
                np.testing.assert_allclose([results["joint"],results["change_high"],results["change_low"]],
                                          [r.joint,r.high_change,r.low_change],atol=1.e-6)
            records.append(results)
        for f in donors:
            one=summary(r,panels,pc,"one", [f])
            other=summary(r,panels,pc,"omit",[v for v in donors if v!=f])
            many.append(dict(**one,omitting_joint=other.get("joint"),omitting_gap=other.get("history_gap")))
        cell.cache_clear()
    out=save(records,"sensitivity")
    by=save(many,"donors")
    print(out.pivot(index="case",columns="mode",values="joint").round(4).to_string())
    print(by[["case","donors","history_gap","target_gap","joint","omitting_joint"]].round(3).to_string(index=False))
    r=z.merge(pd.read_csv(OUT/"uniform.csv")[["a","b","target","joint","abs_high_larger"]],on=["a","b","target"],suffixes=("","_uniform"))
    ps=out[out["mode"]=="primary"].set_index("case")
    orig=out[out["mode"]=="original"].set_index("case")
    for k in ["source_high","source_low","target_high","target_low","history_gap","target_gap"]:
        r[k]=r.case.map(orig[k])
    r["primary_joint"]=r.case.map(ps.joint)
    r["more_change"]=np.select([r.abs_high_larger>=.95,r.abs_low_larger>=.95],[r.high,r.low],default="uncertain")
    r["p_larger"]=np.maximum(r.abs_high_larger,r.abs_low_larger)
    r["all_donors_opposite"]=r.case.map(by.groupby("case").reverse.min())
    save(r[["case","target","donors","high","source_high","target_high","high_change","high_lo","high_hi","high_up",
            "low","source_low","target_low","low_change","low_lo","low_hi","low_up","more_change","p_larger",
            "history_gap","target_gap","all_donors_opposite","joint","joint_uniform","primary_joint"]],"eight")
    print(r[["case","more_change","p_larger","all_donors_opposite","joint","joint_uniform","primary_joint"]].round(4))
if __name__=="__main__":main()
