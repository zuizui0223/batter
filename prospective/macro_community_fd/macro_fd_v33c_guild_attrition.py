"""V33c: descriptive spatial guild richness and relative attrition."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import META,REGIONS,blob
from macro_fd_v33a_cover import archive
OUT=Path("v33c_guild_attrition.json")
REG=("Europe","North_America","East_Asia")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33C_STAGE="+o["status"],flush=True)
def quantities(l,h):
    # columns: A, non-A, mean cell fraction, four stratum richnesses.
    a,n=l[...,0],l[...,1];b,m=h[...,0],h[...,1]
    with np.errstate(divide="ignore",invalid="ignore"):
        rat=np.log(b/a)-np.log(m/n)
        f=lambda a,n:a/(a+n)
        sa=.5*((f(b,n)-f(a,n))+(f(b,m)-f(a,m)))
        sn=.5*((f(a,m)-f(a,n))+(f(b,m)-f(b,n)))
        ar=b/a;nr=m/n
    return np.stack([h[...,2]-l[...,2],b-a,m-n,rat,ar,nr,f(b,m)-f(a,n),sa,sn],axis=-1)
KEYS=["fraction_change","aerial_richness_change","non_aerial_richness_change","log_relative_retention","aerial_retention","non_aerial_retention","ratio_of_means_change","shapley_aerial","shapley_non_aerial"]
def finite(x):return float(x) if np.isfinite(x) else None
def pack(x):return {k:finite(a) for k,a in zip(KEYS,x)}
def weights(b):
    _,inv,n=np.unique(b,return_inverse=True,return_counts=True)
    return 1/(len(n)*n[inv])
def band_score(M,S,names,rc,lat,g):
    low=(lat>=40)&(lat<50);high=(lat>=52)&(lat<60)
    _,b=np.unique(rc//g,axis=0,return_inverse=True)
    out={"low_cells":int(low.sum()),"high_cells":int(high.sum()),"low_blocks":len(set(b[low])),"high_blocks":len(set(b[high]))}
    if min(out["low_cells"],out["high_cells"])<30 or min(out["low_blocks"],out["high_blocks"])<5:
        out["status"]="SUPPORT_STOP";return out
    aero=S[:,v.STRATA.index("A")];a=M@aero;total=M.sum(1);n=total-a
    assert (total>=5).all()
    z=np.c_[a,n,a/total,M@S]
    ids=np.unique(b[low|high]);B=len(ids);arr=np.zeros((2,B,z.shape[1]));exists=np.zeros((2,B),bool)
    means=[];species=[];normalized=[]
    for i,q in enumerate((low,high)):
        ww=weights(b[q]);means.append(ww@z[q]);species.append(ww@M[q]);normalized.append(ww@(M[q]/total[q,None]))
        for j,k in enumerate(ids):
            t=q&(b==k)
            if t.any():arr[i,j]=z[t].mean(0);exists[i,j]=True
    l,h=means;delta=quantities(l,h)
    assert np.isclose(delta[6],delta[7]+delta[8])
    assert np.isclose(normalized[0]@aero,l[2]) and np.isclose(normalized[1]@aero,h[2])
    contribution=(normalized[1]-normalized[0])*(aero-l[2])
    assert np.isclose(contribution.sum(),delta[0],atol=1e-12)
    rng=np.random.default_rng(20261129+g);counts=rng.multinomial(B,np.full(B,1/B),size=1999)
    boot=[]
    for i in range(2):
        d=counts@exists[i].astype(float);boot.append(np.divide(counts@arr[i],d[:,None],out=np.full((1999,z.shape[1]),np.nan),where=d[:,None]>0))
    bs=quantities(*boot);ci={}
    for i,k in enumerate(KEYS):
        q=bs[:,i];q=q[np.isfinite(q)]
        ci[k]={"valid_draws":len(q),"ci95":[float(x) for x in np.quantile(q,[.025,.975])] if len(q)>=1900 else None}
    def tops(idx):
        return [{"species":names[i],"stratum":v.STRATA[int(np.argmax(S[i]))],"mean_incidence_low":float(species[0][i]),"mean_incidence_high":float(species[1][i]),"fraction_contribution":float(contribution[i])} for i in idx if abs(contribution[i])>1e-12]
    order=np.argsort(contribution)
    out.update(status="SCORED",low_means=l.tolist(),high_means=h.tolist(),mean_order=["aerial_richness","non_aerial_richness","aerial_fraction"]+list(v.STRATA),change=pack(delta),bootstrap=ci,
               top_positive=tops(order[-10:][::-1]),top_negative=tops(order[:10]),contribution_sum=float(contribution.sum()))
    # Longitude-strip sensitivity: same longitudinal columns represented in both bands.
    strips=rc[:,1]//g;eligible=[s for s in np.unique(strips) if (low&(strips==s)).sum()>=5 and (high&(strips==s)).sum()>=5]
    if len(eligible)>=3:
        m=[np.mean([z[q&(strips==s)].mean(0) for s in eligible],axis=0) for q in (low,high)]
        out["paired_longitude"]={"strips":len(eligible),"change":pack(quantities(*m))}
    else:out["paired_longitude"]={"status":"SUPPORT_STOP","strips":len(eligible)}
    return out
def selftest():
    l=np.array([20.,10.,2/3,0,0,0,0]);h=np.array([10.,2.,5/6,0,0,0,0]);d=quantities(l,h)
    assert d[1]<0 and d[2]<0 and d[3]>0 and np.isclose(d[6],d[7]+d[8])
def main():
    o={"status":"START","scope":"exploratory mapped richness contrast, not temporal loss or causal mechanism"};save(o)
    try:
        selftest();a=archive();names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index()
        matched=tab.loc[tab.index.intersection(w.index)];assert len(tab)==1034 and len(matched)==234
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)
        full=R.sum(0);o["cohorts"]={}
        for tag,tt,mc,only,ns,nc in [("broad_strict",tab,.8,None,682,7464),("matched_strict",matched,.2,None,168,6573),("vespertilionidae",tab,.8,"vespertilionidae",348,6856)]:
            rows=R[[names.index(n) for n in tt.index]];cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
            keep=tt["dphy_invertebrate"].to_numpy(float)>=1.
            if only:keep&=np.array([fam[n]==only for n in tt.index])
            sub=tt.loc[keep];M=rows[keep];cnt=M.sum(0);mask=base&(cov>=mc)&(cnt>=5)
            assert len(sub)==ns and mask.sum()==nc
            S=np.eye(4)[[v.STRATA.index(s) for s in sub.stratum]]
            record={"roster":ns,"cells":nc,"regions":{}}
            for r in REG:
                q=mask&(reg==r)
                record["regions"][r]={str(g):band_score(M[:,q].T.astype(float),S,sub.index.tolist(),rc[q],abs(lat[q]),g) for g in (5,10)}
            o["cohorts"][tag]=record;save(o)
        o["status"]="COMPLETE";save(o)
        print("V33C_RESULT="+json.dumps(o["cohorts"],allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
