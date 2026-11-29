"""V33f: guild contrast lineage support and influence, fixed V33e cells."""
import json,sys,math
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import REGIONS,META,blob
from macro_fd_v33a_cover import archive
from macro_fd_v33d2_trait_extract import api,download,docx
OUT=Path("v33f_guild_lineage.json")
REG=("Europe","North_America","East_Asia")
CODES=("EA","ET","NF","NG","OA")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33F_STAGE="+o["status"],flush=True)
def means(M,rc,g):
    _,idx,n=np.unique(rc//g,axis=0,return_inverse=True,return_counts=True)
    return (1/(len(n)*n[idx]))@M
def ratio(l,h):
    return float(h/l) if l>1e-12 else None
def group_rat(a,b,codes,k,keep):
    ix=keep&(codes==k)
    return ratio(a[ix].sum(),b[ix].sum())
def contrast(a,b,codes,k,j,keep):
    x=group_rat(a,b,codes,k,keep);y=group_rat(a,b,codes,j,keep)
    return x-y if x is not None and y is not None else None
def influence(a,b,codes,k,j,keep,labels):
    values=[];undefined=[]
    for label in sorted(set(labels[keep])):
        z=contrast(a,b,codes,k,j,keep&(labels!=label))
        if z is None:undefined.append(str(label))
        else:values.append((float(z),str(label)))
    values.sort()
    return {"valid":len(values),"undefined":undefined,"min":values[0] if values else None,"max":values[-1] if values else None}
def permutation(a,b,codes,k,j,labels,seed):
    keep=np.isin(codes,[k,j]); shared=[s for s in sorted(set(labels[keep])) if set(codes[keep&(labels==s)])=={k,j}]
    mask=keep&np.isin(labels,shared)
    groups=[np.flatnonzero(mask&(labels==s)) for s in shared]
    n=[int((mask&(codes==t)).sum()) for t in (k,j)]
    out={"shared_lineages":[str(x) for x in shared],"species_per_guild":dict(zip((k,j),n))}
    if min(n)<2 or contrast(a,b,codes,k,j,mask) is None:out["status"]="SUPPORT_STOP";return out
    d=contrast(a,b,codes,k,j,mask)
    choices=math.prod(math.comb(len(g),int((codes[g]==k).sum())) for g in groups)
    out.update(observed=d,attainable_assignments=str(choices))
    if choices<20:out["status"]="INSUFFICIENT_ASSIGNMENTS";return out
    rng=np.random.default_rng(seed);vals=[];seen=set()
    for _ in range(1999):
        p=codes.copy()
        for g in groups:p[g]=rng.permutation(p[g])
        seen.add(tuple(p[mask]))
        x=contrast(a,b,p,k,j,mask)
        if x is not None:vals.append(x)
    out.update(valid_draws=len(vals),sampled_distinct_assignments=len(seen))
    if len(vals)<1900:out["status"]="NULL_SUPPORT_STOP";return out
    x=np.array(vals);out.update(status="SCORED",null_quantiles=np.quantile(x,[.025,.5,.975]).tolist(),p_directional=float((1+np.sum(x<=d if k=="NF" else x>=d))/(1+len(x))))
    return out
def main():
    o={"status":"START","scope":"exploratory fixed support influence, no causal or evolutionary inference"};save(o)
    try:
        art=api("https://api.figshare.com/v2/articles/6931133/versions/1")
        fs=[f for f in art["files"] if f["id"]==12702617];assert len(fs)==1
        raw,rec=download(fs[0]);assert rec["sha256"]=="55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae";docx(raw)
        d=pd.read_csv("v33d2_jung_table_0.csv",header=None,dtype=str,keep_default_na=False)
        assert list(d.iloc[0,:4])==["Genus","species","Dataset","Guild"]
        t=d.iloc[1:,:4].copy();t.columns=["genus","species","dataset","guild"]
        t=t[t.genus.str.fullmatch(r"[A-Z][a-z]+")&t.species.str.fullmatch(r"[a-z][a-z-]+")].copy()
        t["name"]=(t.genus+"_"+t.species).str.casefold();t["guild"]=t.guild.str.strip()
        assert t.groupby("name").guild.nunique().max()==1
        t=t[~t.guild.eq("")].drop_duplicates("name").set_index("name");assert len(t)==167
        a=archive();names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        rows=R[[names.index(n) for n in tab.index]];full=R.sum(0);cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
        sub=tab[tab.dphy_invertebrate>=1.];M=rows[tab.dphy_invertebrate>=1.];cnt=M.sum(0)
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)
        mask=base&(cov>=.8)&(cnt>=5);assert len(sub)==682 and mask.sum()==7464
        mm=sub.index.isin(t.index);sp=sub.index[mm].to_numpy();assert len(sp)==133
        codes=t.loc[sp,"guild"].to_numpy();assert sorted(set(codes))==list(CODES)
        family=np.array([fam[n] for n in sp]);genus=np.array([n.split("_")[0] for n in sp])
        assert all(isinstance(x,str) and x for x in family)
        M=M[mm].T.astype(float);old=json.loads((ROOT/"V33E_INDEPENDENT_GUILD_RESULT.json").read_text())
        o["regions"]={}
        for r in REG:
            low=mask&(reg==r)&(abs(lat)>=40)&(abs(lat)<50)
            high=mask&(reg==r)&(abs(lat)>=52)&(abs(lat)<60)
            o["regions"][r]={}
            for g in (5,10):
                l,h=means(M[low],rc[low],g),means(M[high],rc[high],g)
                active=(l+h)>0
                keep=np.ones(active.sum(),bool);a0,b0=l[active],h[active];c=codes[active];f=family[active];ge=genus[active];s=sp[active]
                report={"cells":[int(low.sum()),int(high.sum())],"guilds":{},"contrasts":{},"species":[]}
                prior=old["regions"][r][str(g)]["richness"]
                for k in CODES:
                    q=c==k;ix=old["richness_order"].index(k)
                    assert abs(a0[q].sum()-prior["low"][ix])<1e-10 and abs(b0[q].sum()-prior["high"][ix])<1e-10
                    report["guilds"][k]={"species":int(q.sum()),"genera":sorted(set(ge[q])),"families":sorted(set(f[q])),"low":float(a0[q].sum()),"high":float(b0[q].sum()),"retention":group_rat(a0,b0,c,k,keep)}
                for i in range(len(s)):
                    report["species"].append({"name":s[i],"family":f[i],"genus":ge[i],"guild":c[i],"low":float(a0[i]),"high":float(b0[i]),"change":float(b0[i]-a0[i])})
                for k,j in (("NF","NG"),("ET","EA")):
                    key=k+"_minus_"+j;q=np.isin(c,[k,j])
                    report["contrasts"][key]={"retention_difference":contrast(a0,b0,c,k,j,q),"leave_species":influence(a0,b0,c,k,j,q,s),"leave_genus":influence(a0,b0,c,k,j,q,ge),"within_family":permutation(a0,b0,c,k,j,f,20261129+g),"within_genus":permutation(a0,b0,c,k,j,ge,20261129+g)}
                o["regions"][r][str(g)]=report
            save(o)
        o["status"]="COMPLETE";save(o);print("V33F_RESULT="+json.dumps(o["regions"],allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
