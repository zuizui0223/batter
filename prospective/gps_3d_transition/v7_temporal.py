#!/usr/bin/env python3
"""Matched-anchor multi-horizon decomposition, exact recorded elevation conditional on destination."""
import argparse,csv,io,json,hashlib,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.special import gammaln
from scipy.spatial import cKDTree
from pyproj import Transformer
import v2
v1=v2.v1;pre=v1.pre;wall=v1.wall;need=v1.need
H=np.array([300,600,1200]);MODELS=["B","P","G","PG"]
def raw_groups(s,r):
    raw=wall.get(s["url"],180)
    for k,v in s["hash"].items():need(hashlib.new(k,raw).hexdigest()==v,"source digest")
    if "expected_bytes" in s:need(len(raw)==s["expected_bytes"],"source bytes")
    rd=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""));cols={pre.norm(k):k for k in rd.fieldnames}
    def val(a,k):return (a.get(cols.get(pre.norm(k),""),"") or "").strip()
    ny=s["id"]=="nyctalus_noctula";tagcol="trackid" if ny else next((k for k in ["tag-local-identifier","tag-id"] if pre.norm(k) in cols),None)
    xycols=["longitude","latitude"] if ny else s["xy"]
    groups=defaultdict(list);cnt=Counter();projected=[];geo=[]
    for a in rd:
        cnt["raw"]+=1;who=val(a,s["iid"]);t=pre.time(val(a,s["time"]));tag=val(a,tagcol) if tagcol else ""
        if not pre.present(who) or t is None:cnt["invalid_identity_time"]+=1;continue
        if not pre.present(tag):tag=""
        x,y=(pre.number(val(a,k)) for k in xycols);z=pre.number(val(a,s["height"]))
        bad=val(a,"visible").lower() in pre.FALSE or any(val(a,k).lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier"))
        ok=not bad and all(v is not None for v in (x,y,z)) and -180<=x<=180 and -90<=y<=90 and (not ny or bool(tag))
        if ny and ok:
            px,py=(pre.number(val(a,k)) for k in ("x","y"));ok=px is not None and py is not None and t.year in (2019,2020)
            if ok:projected.append([px,py]);geo.append([x,y])
        groups[(who,tag)].append((t.timestamp(),x if ok else np.nan,y if ok else np.nan,z if ok else np.nan))
        cnt["valid" if ok else "break"]+=1
        if ok and tag:cnt["valid_with_track_or_tag"]+=1
    if "expected_rows" in s:need(cnt["raw"]==s["expected_rows"],"row count")
    if ny:
        a=np.asarray(geo);x,y=Transformer.from_crs(4326,25833,always_xy=True).transform(a[:,0],a[:,1]);d=np.linalg.norm(np.column_stack([x,y])-np.asarray(projected),axis=1)
        need(np.median(d)<=10 and d.max()<=50,"projection gate");r["coordinate_check"]={"median_m":float(np.median(d)),"max_m":float(d.max()),"n":len(d)}
    r.update(raw_sha256=hashlib.sha256(raw).hexdigest(),raw_bytes=len(raw),source_counts=dict(cnt),groups=len(groups),individuals=len({k[0] for k in groups}),tag_or_track_field=tagcol,datum=s["datum"])
    return groups
def choose_nearest(t,v,tol):
    j=int(np.searchsorted(t,v));c=[k for k in [j-1,j] if 0<=k<len(t)]
    if not c:return None
    d=[abs(t[k]-v) for k in c];m=min(d)
    if m>tol or sum(abs(x-m)<1e-9 for x in d)>1:return None
    return c[d.index(m)]
def windows(groups):
    rows=[];ids=[];tim=[];speed=[];disjoint=[];counts=Counter()
    for (who,tag),seq in sorted(groups.items()):
        a=np.array(sorted(seq,key=lambda x:x[0]),float)
        if len(a)<5:continue
        t=a[:,0];invalid=~np.isfinite(a).all(1)
        dup=Counter(t);invalid|=np.array([dup[x]>1 for x in t]);gap=np.r_[False,(np.diff(t)<=0)|(np.diff(t)>315)]
        # prefix sums allow exact contiguous eligibility; gap at the preceding fix not relevant.
        bad=np.r_[0,np.cumsum(invalid)];gaps=np.r_[0,np.cumsum(gap)]
        last=-np.inf;last_end=-np.inf
        for i in range(len(t)):
            if invalid[i]:continue
            counts["valid_anchor_candidates"]+=1
            p=choose_nearest(t,t[i]-300,15)
            if p is None or p>=i or invalid[p]:continue
            counts["prior_time_match"]+=1
            _,_,dist=v2.GEO.inv(a[p,1],a[p,2],a[i,1],a[i,2]);v=dist/(t[i]-t[p])
            if not 2<=v<=60:continue
            counts["prior_movement"]+=1
            jj=[choose_nearest(t,t[i]+h,.05*h) for h in H]
            if any(j is None for j in jj) or not i<jj[0]<jj[1]<jj[2]:continue
            counts["all_future_time_matches"]+=1
            k=jj[-1]
            if bad[k+1]-bad[p] or gaps[k+1]-gaps[p+1]:continue
            counts["contiguous_all_valid"]+=1
            _,_,dd=v2.GEO.inv(np.full(3,a[i,1]),np.full(3,a[i,2]),a[jj,1],a[jj,2])
            if np.any(dd/(t[jj]-t[i])>60):continue
            counts["future_speed_qc"]+=1
            if t[i]-last<300:continue
            last=t[i]
            ds=t[p]>last_end
            if ds:last_end=t[k]
            rows.append(a[[p,i,*jj],1:]);ids.append(who);tim.append(t[i]);speed.append(v);disjoint.append(ds)
    counts["thinned_anchors"]=len(rows);counts["disjoint_anchors"]=sum(disjoint)
    return np.asarray(rows,float).reshape(-1,5,3),np.asarray(ids),np.asarray(tim),np.asarray(speed),np.asarray(disjoint,bool),dict(counts)
def prep(s,r):
    groups=raw_groups(s,r);a,ids,t,v,disjoint,counts=windows(groups);r["anchor_attrition"]=counts;r["anchor_individuals"]=len(set(ids))
    if len(ids)<150 or len(set(ids))<8:return None,"RAW_ANCHOR_SUPPORT_STOP"
    xy=a[:,:,:2];z=a[:,:,2];u,inv=np.unique(xy.reshape(-1,2),axis=0,return_inverse=True);tiles=len({tuple(x) for x in np.floor(u).astype(int)});r["terrain_tiles"]=tiles
    if tiles>30:return None,"TILE_BUDGET_STOP"
    sr={};G=wall.raster_join(u,"G",sr)[:,0][inv].reshape(-1,5);r["terrain"]=sr
    ge={};N=wall.geoid(u,"us_nga_egm08_25.tif",ge)[inv].reshape(-1,5)
    hae=s["datum"]=="ellipsoid";Z=z-N if hae else z.copy()
    Z96=None
    if not hae:Z96=Z+wall.geoid(u,"us_nga_egm96_15.tif",ge)[inv].reshape(-1,5)-N
    r["geoid"]=ge
    ok=np.isfinite(G).all(1);r["finite_surface_anchors"]=int(ok.sum());r["surface_coverage"]=float(ok.mean())
    if ok.mean()<.8:return None,"SURFACE_SUPPORT_STOP"
    cnt=Counter(ids[ok]);keep=ok&np.isin(ids,[i for i,n in cnt.items() if n>=10])
    r["eligible_anchors"]=int(keep.sum());r["eligible_individuals"]=len(set(ids[keep]))
    if keep.sum()<150 or len(set(ids[keep]))<8:return None,"INDIVIDUAL_SUPPORT_STOP"
    xy,z,ids,t,v,G,Z,disjoint=[x[keep] for x in (xy,z,ids,t,v,G,Z,disjoint)]
    if Z96 is not None:Z96=Z96[keep]
    phase=(t+xy[:,1,0]*240)%86400/86400*2*np.pi
    B=np.column_stack([np.sin(phase),np.cos(phase),v,G[:,1]])
    dG=G[:,2:]-G[:,1,None]
    w=v1.wt(ids)
    r["delta_terrain_sd_m"]=np.sqrt(w@((dG-w@dG)**2)).tolist()
    r["individual_anchor_counts_sorted"]=sorted(Counter(ids).values())
    return {"xy":xy,"ids":ids,"B":B,"G":G,"Z":Z,"Z96":Z96,"dG":dG,"disjoint":disjoint},"READY"
def folds(d):
    ids=d["ids"];u=sorted(set(ids),key=v1.digest);im={x:i%5 for i,x in enumerate(u)};f=np.array([im[x] for x in ids])
    xy=d["xy"];x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(xy[:,1,0],xy[:,1,1]);rc=np.floor(np.column_stack([x,y])/2000).astype(int);sf=(rc[:,0]+2*rc[:,1])%3
    a=np.deg2rad(xy[:,:,0]);b=np.deg2rad(xy[:,:,1]);xyz=6371000*np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],axis=-1)
    ff={"individual":[(f!=i,f==i) for i in range(5)],"joint":[]}
    for s in range(3):
        loc=sf==s
        if not loc.any():continue
        dd=cKDTree(xyz[loc].reshape(-1,3)).query(xyz.reshape(-1,3))[0].reshape(-1,5)
        tr=(~loc)&(dd>500).all(1)
        for i in range(5):ff["joint"].append((tr&(f!=i),loc&(f==i)))
    return ff
def model(X,y,ids):
    w=v1.wt(ids);mu,sd,XX=v2.design_x(X,w);m=v1.fit_t(XX,y,w)
    return mu,sd,m
def predict(m,X,y):
    mu,sd,p=m;Z=np.clip((X-mu)/sd,-4,4);m0=p["b"][0]+((Z-p["mu"])/p["scale"])@p["b"][1:]
    e=(y-m0)/p["sd"];nll=np.log(p["sd"])+.5*np.log(4*np.pi)+gammaln(2)-gammaln(2.5)+2.5*np.log1p(e*e/4)
    need(np.isfinite(nll).all(),"density")
    return nll,abs(y-m0)
def evaluate(d,Z,mask):
    ids=d["ids"];G=d["G"];prior=Z[:,1]-G[:,1];Y=Z[:,2:]-G[:,1,None];out={}
    for mode,ff in folds(d).items():
        V=np.full((len(ids),3,4),np.nan);A=V.copy();held=np.zeros(len(ids),bool);rows=[];stops=Counter()
        for i,(tr,te) in enumerate(ff):
            tr=tr&mask;te=te&mask
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"leak")
            try:
                vv=np.zeros((te.sum(),3,4));aa=vv.copy()
                for h in range(3):
                    X=[d["B"],np.column_stack([d["B"],prior]),np.column_stack([d["B"],d["dG"][:,h]]),np.column_stack([d["B"],prior,d["dG"][:,h]])]
                    for j,x in enumerate(X):
                        m=model(x[tr],Y[tr,h],ids[tr]);vv[:,h,j],aa[:,h,j]=predict(m,x[te],Y[te,h])
            except ValueError as e:stops[str(e)[:100]]+=1;continue
            V[te]=vv;A[te]=aa;held[te]=True;rows.append({"fold":i,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te]))})
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops)};continue
        u=sorted(set(ids[held]));W=np.array([V[held&(ids==i)].mean(0) for i in u]);M=np.array([A[held&(ids==i)].mean(0) for i in u]);fix=np.array([abs(Y[held&(ids==i)]-prior[held&(ids==i),None]).mean(0) for i in u])
        rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)))
        def gain(x):return {"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(u)}
        def res(T):
            P=T[:,:,2]-T[:,:,3];E=T[:,:,1]-T[:,:,3]
            return {"loss":{str(h):dict(zip(MODELS,T[:,k].mean(0).tolist())) for k,h in enumerate(H)},"P":{str(h):gain(P[:,k]) for k,h in enumerate(H)},"G":{str(h):gain(E[:,k]) for k,h in enumerate(H)},"P_short_minus_long":gain(P[:,0]-P[:,2]),"G_long_minus_short":gain(E[:,2]-E[:,0]),"relative_shift":gain((E[:,2]-P[:,2])-(E[:,0]-P[:,0])),"crossover_means":bool(P[:,0].mean()>E[:,0].mean() and E[:,2].mean()>P[:,2].mean())}
        nll=res(W);mae=res(M);cov=float(held.sum()/mask.sum());support=cov==1 if mode=="individual" else cov>=.7 and len(u)>=5
        def gate(a):return a["gain"]>0 and a["interval"][0]>0 and a["positive"]>=math.ceil(2*len(u)/3)
        passed=support and all(gate(x) for x in [nll["P"]["300"],nll["G"]["1200"],nll["P_short_minus_long"],nll["G_long_minus_short"]])
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","coverage":cov,"anchors":int(held.sum()),"individuals":len(u),"nll":nll,"mae":mae,"fixed_persistence_mae":dict(zip(map(str,H),fix.mean(0).tolist())),"temporal_gate":bool(passed),"folds":rows,"stops":dict(stops)}
    return out
def selftest():
    # Same start reference cancels neither future terrain nor future elevation.
    rng=np.random.default_rng(77);ids=np.repeat(np.arange(10),25);x=rng.normal(size=(250,2));y=10+25*x[:,0]+40*x[:,1]+rng.standard_t(4,size=250)*5
    p=model(x,y,ids);n,a=predict(p,x,y);need(a.mean()<10 and np.isfinite(n).all(),"synthetic model")
    t=np.array([0.,300,600,900,1200,1500]);need(choose_nearest(t,300,15)==1 and choose_nearest(t,450,151) is None,"time matcher")
    return {"synthetic_mae":float(a.mean()),"nearest_tie_check":True}
def main():
    a=argparse.ArgumentParser();a.add_argument("--panel",required=True);a.add_argument("--out",type=Path,required=True);b=a.parse_args();b.out.mkdir(parents=True,exist_ok=True)
    s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==b.panel)
    r={"panel":b.panel,"taxon":s["taxon"],"status":"START","primary_terrestrial_HAE":s["datum"]=="ellipsoid" and not s.get("marine_control",False),"marine_control":bool(s.get("marine_control",False))}
    try:
        r["synthetic"]=selftest();d,status=prep(s,r);r["status"]=status
        if d is not None:
            mask=np.ones(len(d["ids"]),bool);r["validation"]=evaluate(d,d["Z"],mask)
            r["primary_temporal_gate"]=all(r["validation"].get(k,{}).get("temporal_gate",False) for k in ["individual","joint"])
            if d["Z96"] is not None:r["EGM96_assumption_validation"]=evaluate(d,d["Z96"],mask)
            c=Counter(d["ids"][d["disjoint"]]);dis=d["disjoint"]&np.isin(d["ids"],[i for i,n in c.items() if n>=10])
            r["disjoint_support"]={"anchors":int(dis.sum()),"individuals":len(set(d["ids"][dis]))}
            if dis.sum()>=150 and len(set(d["ids"][dis]))>=8:r["disjoint_validation"]=evaluate(d,d["Z"],dis)
            r["status"]="TEMPORAL_DECOMPOSITION_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar)
    (b.out/"receipt.json").write_text(payload+"\n",encoding="utf8")
    print("GPS_3D_V7_RESULT "+payload,flush=True)
if __name__=="__main__":main()
