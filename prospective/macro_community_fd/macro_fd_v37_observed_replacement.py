"""V37: matched observed-label turnover and conditional replacement transport."""
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
import itertools,hashlib,io,json,math,os,zipfile
import numpy as np,pandas as pd,requests
from pyproj import Transformer
import macro_fd_v34_global_sensory_geography as q
import macro_fd_v35_paired_sensory_disparity as old35
import macro_fd_v32_regional_pool_transfer as v
import macro_fd_v36_functional_analog_transport as tr
import macro_fd_v15_batamp_admission as ba
from macro_fd_v17_batamp_sorting import components
OUT=Path("macro_fd_v37_result.json")
ROOT=Path(__file__).resolve().parent
DOM=tr.DOMAINS
SEED=20261129
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=q.numpy_scalar)+"\n")
    print("V37_STAGE",o["status"],flush=True)
def get36():
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15310654534/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},timeout=(20,60),stream=True) as r:
        r.raise_for_status();data=bytearray()
        for b in r.iter_content(65536):
            data.extend(b)
            if len(data)>4*1024**2:raise ValueError("archive cap")
    assert q.digest(data)=="0aba70df2285f320d0172825af1fa61a2778408ca9e69b8fe2f6a9e285870577"
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert z.testzip() is None;raw=z.read("macro_fd_v36_result.json")
    assert q.digest(raw)=="50f0ea0cb0a8d79492d3482f9225c7f54f4acc0a429daf02b577b2157a3d8d13"
    return json.loads(raw)
def traits(o):
    old=get36();p=old35.prior_result();a=q.source(o);names,R,shape,crs,T=q.read_ranges(o);w=q.wing(o)
    assert all(o[k]==p[k] for k in ["range_source","trait_source","acoustic_source"])
    aa,bb,_=v.acquire(o);tab=v.mapping(aa,bb,names,w,o).sort_index()
    assert o["sources"]==old["sources"] and o["trait_mapping"]==old["trait_mapping"]
    nm=sorted(set(p["roster"]["joint_names"])&set(tab.index));assert nm==old["roster"]["names"] and len(nm)==139
    g=q.group_ids([n.split("_")[0] for n in nm]);assert len(set(g))==65
    raw=w.loc[nm,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float);raw[:,1:]=np.log(raw[:,1:]);Z=q.zscore(raw)
    Ac=q.zscore(np.log(a.loc[nm,["PF","Call  Dur"]].to_numpy(float)))
    S=np.eye(4)[[v.STRATA.index(x) for x in tab.loc[nm,"stratum"]]]
    J=(tab.loc[nm,v.COARSE].to_numpy(float)[:,:,None]*S[:,None,:]).reshape(len(nm),12)
    D=np.stack([q.distance(x) for x in (Z[:,:2],Ac,Z[:,2:3],J)])
    assert np.allclose(D.sum((1,2))/(len(nm)*(len(nm)-1)),1)
    return nm,g,D
def observations(o,nm):
    prior=json.loads((ROOT/"MACRO_FD_V15_BATAMP_RESULT.json").read_text())
    o["batamp_files"]={k:ba.verify(ba.ROOT,ba.PIN,k,ba.FILES.get(k)) for k in [*ba.FILES,"analysis/README.md","analysis/merge.py","ui/src/config.js","ui/data/summary.json"]}
    assert o["batamp_files"]==prior["files"]
    spec=ba.dictionary((ba.ROOT/"ui/src/config.js").read_text());d=pd.read_feather(ba.ROOT/"ui/static/data/detectors.feather");s=pd.read_feather(ba.ROOT/"ui/static/data/spp_detections.feather")
    ba.numbers(d,["id","siteId","micHt","lat","lon"]);ba.numbers(s,["detId","year","month","species","detections","detectionNights","detectorNights"])
    assert len(d)==9485 and len(s)==262107 and d.id.is_unique and s.detId.isin(d.id).all() and not s.duplicated(["detId","year","month","species"]).any()
    assert ((s.detections>0)==(s.detectionNights>0)).all() and (s.detectionNights<=s.detectorNights).all() and s.detections.sum()==6982180
    s["name"]=s.species.map(spec);assert s.name.notna().all()
    for k in ("source","countType","dataset","micType","detType","callId"):d[k]=d[k].astype(object).fillna("").astype(str).str.strip()
    good=d.lon.between(-170,-50)&d.lat.between(15,70)&np.isfinite(d.siteId)&np.isfinite(d.micHt)&d.micHt.gt(0)&d.source.isin(["batamp","nabat"])&d.countType.isin(["a","p"])&d.dataset.ne("")
    d=d.loc[good,["id","siteId","source","countType","dataset","lat","lon","micHt","micType","detType","callId"]].copy()
    pj=Transformer.from_crs(4326,6933,always_xy=True);d["x"],d["y"]=pj.transform(d.lon.to_numpy(),d.lat.to_numpy())
    s=s.loc[s.year.between(2001,2025)&s.month.between(5,9)&s.detectorNights.ge(5)].merge(d,left_on="detId",right_on="id",validate="many_to_one")
    exact=s.name.str.fullmatch(r"[a-z]+_[a-z-]+")&~s.name.str.split("_").str[-1].isin(["sp","spp","cf","aff","unknown","indet"])
    o["observation_census"]={"region_detectors":len(d),"period_effort_rows":len(s),"unclassified_rows":int((~exact).sum()),"unclassified_positive_rows":int((~exact&s.detectionNights.gt(0)).sum())}
    s=s.loc[exact].copy();pos={n:i for i,n in enumerate(nm)}
    o["observation_census"]["exact_matched_taxa"]=sorted(set(s.name)&set(pos))
    rows=[];allgroups=0;eligible_labels=Counter()
    for _,h in s.groupby(["detId","year","month","detectorNights"],observed=True,sort=False):
        assert h.name.is_unique
        allgroups+=1;full=tuple(sorted(h.name));matched=tuple(n for n in full if n in pos)
        if len(matched)<5 or len(matched)/len(full)<.5:continue
        r=h.iloc[0];positive=set(h.loc[h.detectionNights.gt(0),"name"]);p=tuple(sorted(pos[n] for n in positive if n in pos))
        rows.append({k:r[k] for k in ("detId","siteId","year","month","detectorNights","source","countType","dataset","x","y","micHt","micType","detType","callId")}|{"full":full,"positive":p,"matched_n":len(matched),"full_n":len(full),"positive_n":len(positive),"positive_coverage":len(p)/len(positive) if positive else 1.})
    o["observation_census"]["effort_groups"]=allgroups;o["observation_census"]["eligible_before_dedup"]=len(rows)
    if not rows:return pd.DataFrame()
    t=pd.DataFrame(rows).sort_values(["matched_n","full_n","detectorNights","detId"],ascending=[False,False,False,True]).drop_duplicates(["siteId","source","countType","year","month"]).reset_index(drop=True)
    t["component"]=components(t);t["component"]=t.component.map(lambda x:repr(x))
    o["observation_census"].update(units=len(t),sites=int(t.siteId.nunique()),components=int(t.component.nunique()),matched_species=int(len(set(i for u in t.full for i in u if i in pos))),positive_species=int(len(set(i for p in t.positive for i in p))),positive_coverage_quantiles=np.quantile(t.positive_coverage,[0,.25,.5,.75,1]).tolist(),years={str(k):int(a) for k,a in t.year.value_counts().items()},source_counts={str(k):int(a) for k,a in t.source.value_counts().items()})
    return t
def make_pairs(t,grain,g):
    t=t.copy();t["bx"]=np.floor(t.x/grain).astype(int);t["by"]=np.floor(t.y/grain).astype(int)
    cols=["source","dataset","countType","year","month","detectorNights","full","bx","by"]
    out=[];reasons=Counter();total=0;group_sizes=[]
    for _,a in t.groupby(cols,sort=True,observed=True):
        a=a.sort_values(["x","y","siteId","detId"]).drop_duplicates("siteId");group_sizes.append(len(a))
        r=a.to_dict("records")
        for u,z in zip(r[::2],r[1::2]):
            total+=1
            assert u["siteId"]!=z["siteId"] and u["component"]==z["component"]
            if min(u["positive_coverage"],z["positive_coverage"])<.5:reasons["low_positive_coverage"]+=1;continue
            l=tuple(sorted(set(u["positive"])-set(z["positive"])));h=tuple(sorted(set(z["positive"])-set(u["positive"])))
            if min(len(l),len(h))<2:reasons["fewer_than_two_changes_each_side"]+=1;continue
            pool=tuple(sorted(l+h));counts=Counter(int(g[i]) for i in l);ng=Counter(int(g[i]) for i in pool)
            nalloc=math.prod(math.comb(n,counts[k]) for k,n in ng.items())
            out.append({"l":l,"h":h,"pool":pool,"block":(u["bx"],u["by"]),"sitepair":tuple(sorted([u["siteId"],z["siteId"]])),"component":u["component"],"source":u["source"],"year":int(u["year"]),"nalloc":nalloc,"same_instrument":all(u[k] and u[k]==z[k] for k in ("micType","detType","callId")),"same_mic_height":u["micHt"]==z["micHt"]})
    assert len(out)+sum(reasons.values())==total
    def support(rows):
        sp={i for r in rows for i in r["pool"]}
        return {"pairs":len(rows),"sites":len({s for r in rows for s in r["sitepair"]}),"site_pairs":len({r["sitepair"] for r in rows}),"blocks":len({r["block"] for r in rows}),"components":len({r["component"] for r in rows}),"species":len(sp),"genera":len(set(g[list(sp)])) if sp else 0,"same_instrument_pairs":sum(r["same_instrument"] for r in rows),"same_mic_height_pairs":sum(r["same_mic_height"] for r in rows)}
    s=support(out);m=support([r for r in out if r["nalloc"]>1])
    s["admitted"]=bool(s["pairs"]>=100 and s["sites"]>=60 and s["blocks"]>=15 and s["components"]>=10 and s["species"]>=8 and s["genera"]>=5)
    m["admitted"]=bool(m["pairs"]>=50 and m["blocks"]>=10 and m["components"]>=8)
    return out,{"total_outcome_blind_pairs":total,"groups":len(group_sizes),"groups_ge2_sites":sum(n>=2 for n in group_sizes),"excluded":dict(reasons),"all":s,"mobile":m,"allocation_quantiles":np.quantile([r["nalloc"] for r in out],[0,.25,.5,.75,1]).tolist() if out else None}
def conditional(row,g,fit,seed,rich_only=False):
    pool=row["pool"];left=row["l"];target=fit(left,row["h"])
    grp=defaultdict(list)
    for i in pool:grp[0 if rich_only else int(g[i])].append(i)
    cnt=Counter(0 if rich_only else int(g[i]) for i in left)
    groups=sorted(grp);nalloc=math.prod(math.comb(len(grp[k]),cnt[k]) for k in groups)
    if not rich_only:assert nalloc==row["nalloc"]
    if nalloc<=4096:
        sets=(tuple(sorted(itertools.chain.from_iterable(p))) for p in itertools.product(*(itertools.combinations(grp[k],cnt[k]) for k in groups)))
        n=nalloc
    else:
        rng=np.random.default_rng(seed)
        sets=(tuple(sorted(i for k in groups for i in rng.choice(grp[k],cnt[k],replace=False))) for _ in range(1999));n=1999
    total=np.zeros(len(DOM));num=0
    for l in sets:
        h=tuple(sorted(set(pool)-set(l)));total+=fit(l,h);num+=1
    assert n==num
    return target,total/n,n
def weighted(rows,obs,exp,key):
    # Equal group, then distinct site pair, then its repeat comparisons.
    group=defaultdict(lambda:defaultdict(list))
    for i,r in enumerate(rows):group[r[key]][r["sitepair"]].append(i)
    m=[];e=[]
    for k,sites in sorted(group.items(),key=lambda x:str(x[0])):
        m.append(np.mean([obs[ix].mean(0) for ix in sites.values()],axis=0))
        e.append(np.mean([exp[ix].mean(0) for ix in sites.values()],axis=0))
    a=np.array(m);b=np.array(e);delta=b-a
    u=a.mean(0);z=b.mean(0);d=delta.mean(0)
    loo=(delta.sum(0)-delta)/(len(a)-1) if len(a)>1 else np.zeros_like(delta)
    rng=np.random.default_rng(SEED)
    boot=delta[rng.integers(0,len(a),(9999,len(a))),4].mean(1)
    return {"observed":u.tolist(),"expected":z.tolist(),"absolute_gain":d.tolist(),"relative_gain":[float(x/y) if y>1e-14 else None for x,y in zip(d,z)],"groups":len(a),"positive_groups":int((delta[:,4]>1e-12).sum()),"joint_gain_deletion_range":[float(loo[:,4].min()),float(loo[:,4].max())],"joint_gain_bootstrap_95":np.quantile(boot,[.025,.975]).tolist()}
def score(rows,g,D):
    @lru_cache(maxsize=200000)
    def fit(l,h):
        return tr.transport(D,np.array(l),np.array(h)) if l<=h else fit(h,l)
    obs=[];ex=[];rich=[];alloc=[]
    for i,r in enumerate(rows):
        a,b,n=conditional(r,g,fit,SEED+i);_,c,_=conditional(r,g,fit,SEED+i,True)
        obs.append(a);ex.append(b);rich.append(c);alloc.append(n)
    obs=np.array(obs);ex=np.array(ex);rich=np.array(rich);mobile=np.array([r["nalloc"]>1 for r in rows])
    def summaries(mask):
        rs=[r for r,k in zip(rows,mask) if k];a=obs[mask];b=ex[mask];c=rich[mask]
        return {"pairs":len(rs),"conditional_block":weighted(rs,a,b,"block"),"conditional_component":weighted(rs,a,b,"component"),"richness_only_block":weighted(rs,a,c,"block")}
    out={"all":summaries(np.ones(len(rows),bool)),"mobile":summaries(mobile),"allocated_draws":int(sum(alloc)),"transport_cache":fit.cache_info()._asdict(),"periods":{}}
    for name,lo,hi in [("historical",2001,2018),("v17",2019,2022),("recent",2023,2025)]:
        m=mobile&np.array([lo<=r["year"]<=hi for r in rows])
        if m.sum()>=20:out["periods"][name]=summaries(m)
        else:out["periods"][name]={"pairs":int(m.sum()),"status":"descriptive_support_stop"}
    a=out["mobile"]["conditional_block"];b=out["mobile"]["conditional_component"]
    out["pass"]=bool(all(x["absolute_gain"][4]>0 and x["positive_groups"]/x["groups"]>=.6 and x["joint_gain_deletion_range"][0]>0 for x in (a,b)) and a["joint_gain_bootstrap_95"][0]>0)
    return out
def main():
    o={"status":"START","stage":"V37 matched actual recorded-label replacement","domains":DOM,"tests":{}}
    try:
        tr.test();nm,g,D=traits(o);o["roster"]={"species":len(nm),"genera":len(set(g))}
        o["status"]="TRAITS";save(o);t=observations(o,nm);o["status"]="OBSERVATION_SUPPORT";save(o)
        if len(t)==0:o["status"]="NO_UNITS";save(o);return
        for grain in (400000,200000):
            r,s=make_pairs(t,grain,g);o["tests"][str(grain)]=s;o["status"]="PAIR_SUPPORT_"+str(grain);save(o)
            print("V37_SUPPORT",grain,json.dumps(s,default=q.numpy_scalar),flush=True)
            if not (s["all"]["admitted"] and s["mobile"]["admitted"]):continue
            s["score"]=score(r,g,D);o["status"]="SCORED_"+str(grain);save(o)
            print("V37_SCORE",grain,json.dumps(s["score"],default=q.numpy_scalar),flush=True)
        o["primary_pass"]=all(s.get("score",{}).get("pass",False) for s in o["tests"].values())
        o["status"]="COMPLETE";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,AssertionError):o["validation"]=str(e)[:180]
        save(o);raise
if __name__=="__main__":main()
