"""V33e independent guild code validation on fixed V33a support."""
import io,json,hashlib,sys,zipfile,re
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import REGIONS
from macro_fd_v33a_cover import archive
from macro_fd_v33d2_trait_extract import api,download,docx
from macro_fd_v33c_guild_attrition import band_score
OUT=Path("v33e_guild_validation.json")
REG=("Europe","North_America","East_Asia")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33E_STAGE="+o["status"],flush=True)
def summary(x,rc,lat,g):
    masks=[(lat>=40)&(lat<50),(lat>=52)&(lat<60)]
    _,b=np.unique(rc//g,axis=0,return_inverse=True)
    out={"cells":[int(m.sum()) for m in masks],"blocks":[len(set(b[m])) for m in masks]}
    if min(out["cells"])<30 or min(out["blocks"])<5:
        out["status"]="SUPPORT_STOP";return out
    ids=np.unique(b[masks[0]|masks[1]])
    arr=np.zeros((2,len(ids),x.shape[1]));exists=np.zeros((2,len(ids)),bool)
    for i,m in enumerate(masks):
        for j,k in enumerate(ids):
            q=m&(b==k)
            if q.any():arr[i,j]=x[q].mean(0);exists[i,j]=True
    mean=[arr[i,exists[i]].mean(0) for i in range(2)]
    rng=np.random.default_rng(20261129+g)
    counts=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=1999)
    boot=[]
    for i in range(2):
        den=counts@exists[i].astype(float)
        boot.append(np.divide(counts@arr[i],den[:,None],out=np.full((1999,x.shape[1]),np.nan),where=den[:,None]>0))
    with np.errstate(divide="ignore",invalid="ignore"):
        retention=np.divide(mean[1],mean[0],out=np.full(x.shape[1],np.nan),where=mean[0]>0)
        r=boot[1]/boot[0]
    def finite(a):return float(a) if np.isfinite(a) else None
    def ci(a):
        z=a[np.isfinite(a)];return np.quantile(z,[.025,.975]).tolist() if len(z)>=1900 else None
    out.update(status="SCORED",low=mean[0].tolist(),high=mean[1].tolist(),change=(mean[1]-mean[0]).tolist(),retention=[finite(a) for a in retention],
               change_ci95=[ci(a) for a in (boot[1]-boot[0]).T],retention_ci95=[ci(a) for a in r.T])
    return out
def main():
    o={"status":"START","scope":"independent nominal guild labels; no inferred behavior or measured altitude"};save(o)
    try:
        a=api("https://api.figshare.com/v2/articles/6931133/versions/1")
        f=[f for f in a["files"] if f["id"]==12702617];assert len(f)==1
        raw,rec=download(f[0]);assert rec["sha256"]=="55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae"
        docx(raw)
        d=pd.read_csv("v33d2_jung_table_0.csv",header=None,dtype=str,keep_default_na=False)
        assert list(d.iloc[0,:4])==["Genus","species","Dataset","Guild"]
        t=d.iloc[1:,:4].copy();t.columns=["genus","species","dataset","guild"]
        t=t[t.genus.str.fullmatch(r"[A-Z][a-z]+")&t.species.str.fullmatch(r"[a-z][a-z-]+")].copy()
        t["name"]=(t.genus+"_"+t.species).str.casefold();t["guild"]=t.guild.str.strip()
        conflicts=t.groupby("name").guild.nunique();bad=conflicts[conflicts!=1].index
        missing=t[t.guild.eq("")].name.unique().tolist()
        t=t[~t.name.isin(bad)&~t.guild.eq("")].drop_duplicates("name").set_index("name")
        o["source"]={"receipt":rec,"binomial_rows":int(len(conflicts)),"unique_admitted":len(t),"conflicts":bad.tolist(),"missing_guild":missing,"code_counts":t.guild.value_counts().to_dict()}
        o["status"]="EUROBATRAIT_INVENTORY";save(o)
        ar=api("https://api.figshare.com/v2/articles/21777161/versions/1")
        receipt=json.loads((ROOT/"V33D2_TRAIT_SOURCE_RESULT.json").read_text())["inventory"]["sources"]["eurobatrait"]["files"]
        hashes={f["name"]:f["verified"]["sha256"] for f in receipt if "verified" in f}
        inv={}
        for f in ar["files"]:
            if not f["name"].startswith(("02_","04_","06_","08_","13_","Trait_description")):continue
            b0,r0=download(f);assert r0["sha256"]==hashes[f["name"]]
            z=pd.read_csv(io.BytesIO(b0),dtype=str,keep_default_na=False)
            if "verbatimTraitName" in z:
                inv[f["name"]]={}
                for trait,g in z.groupby("verbatimTraitName"):
                    values=g.verbatimTraitValue
                    num=pd.to_numeric(values,errors="coerce")
                    inv[f["name"]][trait]={"rows":len(g),"species":g.verbatimScientificName.nunique(),"numeric_fraction":float(num.notna().mean()),"values":sorted(set(values)) if values.nunique()<=40 else None,"method_counts":g.verbatimTraitMethod.value_counts().head(15).to_dict()}
            else:
                inv[f["name"]]=z[z.Category.isin(["foraging_habitat","physiology","diet","distribution","acoustic_signature"])].to_dict("records")
        o["eurobatrait_inventory"]=inv
        o["status"]="RANGE_REPLAY";save(o)
        a=archive();names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        rows=R[[names.index(n) for n in tab.index]];full=R.sum(0)
        cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
        sub=tab[tab.dphy_invertebrate>=1.];M=rows[tab.dphy_invertebrate>=1.];cnt=M.sum(0)
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)
        mask=base&(cov>=.8)&(cnt>=5);assert len(sub)==682 and mask.sum()==7464
        mm=sub.index.isin(t.index);names_m=sub.index[mm]
        q=t.loc[names_m,"guild"];codes=sorted(q.unique())
        S=np.eye(4)[[v.STRATA.index(s) for s in sub.stratum]]
        Sm=S[mm];C=np.eye(len(codes))[[codes.index(x) for x in q]]
        cross=pd.crosstab(sub.loc[names_m,"stratum"],q)
        o["match"]={"n":int(mm.sum()),"source_unmatched":sorted(set(t.index)-set(sub.index)),"strict_unmatched":sub.index[~mm].tolist(),"contingency":cross.to_dict(),"code_counts":q.value_counts().to_dict(),"codes":codes}
        a0=M.T@S[:,v.STRATA.index("A")];n0=cnt-a0
        m=M[mm].T.astype(float);total=m.sum(1);a1=m@Sm[:,v.STRATA.index("A")];n1=total-a1
        counts=m@C
        x=np.c_[cnt,total,total/np.maximum(cnt,1),a0,n0,a1,n1,counts]
        o["richness_order"]=["full_strict","matched_strict","matched_coverage","full_A","full_non_A","matched_A","matched_non_A"]+codes
        o["regions"]={}
        for r in REG:
            k=mask&(reg==r);ks=k&(total>0)
            for g in (5,10):
                o["regions"].setdefault(r,{})[str(g)]={"richness":summary(x[k],rc[k],abs(lat[k]),g),"conditional_fractions":summary(np.c_[a0[ks]/cnt[ks],a1[ks]/total[ks],counts[ks]/total[ks,None]],rc[ks],abs(lat[ks]),g)}
        o["fraction_order"]=["full_A","matched_A"]+codes
        o["status"]="COMPLETE";save(o)
        print("V33E_RESULT="+json.dumps({k:o[k] for k in ("source","match","richness_order","fraction_order","regions","eurobatrait_inventory")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
