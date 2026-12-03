#!/usr/bin/env python3
"""Stationary-looking GPS repeatability and independent shoreline reference audit."""
import argparse,csv,hashlib,io,json,math,zipfile,logging
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np
from scipy.special import logsumexp,ndtr
from scipy.optimize import minimize_scalar,brentq
from scipy.spatial import cKDTree
from pyproj import Transformer
import v2
v1=v2.v1;pre=v1.pre;wall=v1.wall;need=v1.need
GEO=v2.GEO
SCALES=np.sqrt([2.,17.,32.]);MIX=np.array([.81,.18,.01])
PANEL_NAMES=["hypsignathus","phyllostomus_2023","eidolon"]
SHORE_URL="https://ftp.soest.hawaii.edu/gshhg/gshhg-shp-2.3.7.zip"
def read_source(panel,r):
    lag,tol,expected=v1.PANELS[panel]
    s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==panel)
    need(s["datum"]=="ellipsoid" and s["height"]=="height-above-ellipsoid","HAE required")
    raw=wall.get(s["url"],180);inv=pre.inventory(raw,s)
    need(inv["counts"]["nonoverlapping_movement_candidate_pairs"]==expected,"source pair replay")
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    cols={pre.norm(k):k for k in reader.fieldnames}
    tagcol=next((cols[k] for k in ["tag_local_identifier","tag_id"] if k in cols),None)
    def val(row,k):return row.get(cols.get(pre.norm(k),""),"") or ""
    groups=defaultdict(list);n=Counter()
    for a in reader:
        i=val(a,s["iid"]).strip();t=pre.time(val(a,s["time"]))
        if not pre.present(i) or t is None:n["invalid_id_time"]+=1;continue
        tag=(a.get(tagcol,"") or "").strip() if tagcol else ""
        tag=tag if pre.present(tag) else ""
        x,y=(pre.number(val(a,k)) for k in s["xy"]);z=pre.number(val(a,s["height"]))
        bad=val(a,"visible").strip().lower() in pre.FALSE or any(val(a,k).strip().lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier"))
        valid=not bad and x is not None and y is not None and z is not None and -180<=x<=180 and -90<=y<=90
        groups[(i,tag)].append((t.timestamp(),float(x) if valid else np.nan,float(y) if valid else np.nan,float(z) if valid else np.nan))
        n["valid_rows" if valid else "break_rows"]+=1
        if valid and tag:n["valid_rows_known_tag"]+=1
    r.update(source_sha256=inv["sha256"],raw_rows=inv["rows"],source_counts=inv["counts"],source_quality_columns=inv["quality_columns"],tag_column=tagcol,group_count=len(groups),raw_qc=dict(n),lag_seconds=lag,tolerance_seconds=tol)
    # Reuse byte-identical downloaded raw source in the v2 adapter, no write of raw file.
    original=wall.get
    def cached(url,timeout=90):
        return raw if url==s["url"] else original(url,timeout)
    wall.get=cached
    return groups,lag,tol
def stationary(groups,lag,tol,radius):
    pos=[];height=[];ids=[];known=[];phase=[]
    ai,aj=np.array(list(combinations(range(5),2))).T
    for (who,tag),seq in groups.items():
        seq=sorted(seq,key=lambda x:x[0]);a=np.array(seq,float)
        if len(a)<5:continue
        dup=Counter(a[:,0]);k=0
        while k+4<len(a):
            z=a[k:k+5]
            if np.isfinite(z).all() and all(dup[t]==1 for t in z[:,0]) and np.all(abs(np.diff(z[:,0])-lag)<=tol):
                _,_,d=GEO.inv(z[ai,1],z[ai,2],z[aj,1],z[aj,2])
                if np.max(d)<=radius:
                    ids.append(who);known.append(bool(tag));pos.append(z[:,1:3]);height.append(z[:,3]);phase.append(((z[0,0]+z[0,1]*240)%86400)/3600);k+=5;continue
            k+=1
    p=np.asarray(pos,float).reshape(-1,5,2);z=np.asarray(height,float).reshape(-1,5)
    return dict(ids=np.asarray(ids,str),known=np.asarray(known,bool),xy=p,z=z,phase=np.asarray(phase,float),short=np.column_stack([z[:,1]-z[:,0],z[:,3]-z[:,2]]),long=z[:,4]-z[:,0])
def eligible(d,mask,min_per=3):
    ids=d["ids"];c=Counter(ids[mask])
    return mask&np.isin(ids,[i for i,n in c.items() if n>=min_per])
def supports(d,mask,minimum=5):
    return int(mask.sum())>=20 and len(set(d["ids"][mask]))>=minimum
def values(d,mask,kind):
    z=d[kind][mask];ids=d["ids"][mask]
    if kind=="short":return z.ravel(),np.repeat(ids,2)
    return z,ids
def nll(z,sigma):
    sd=sigma*SCALES
    return -logsumexp(np.log(MIX)[None,:]-np.log(sd)[None,:]-.5*np.log(2*np.pi)-.5*(np.asarray(z)[:,None]/sd[None,:])**2,axis=1)
def fit_sigma(d,mask,kind):
    need(supports(d,mask),"stationary support")
    z,ids=values(d,mask,kind);w=v1.wt(ids)
    f=lambda ls:float(w@nll(z,np.exp(ls)))
    opt=minimize_scalar(f,bounds=(0,np.log(200)),method="bounded",options={"xatol":1e-9})
    need(opt.success and np.isfinite(opt.fun),"scale optimizer")
    ls=float(opt.x);sigma=float(np.exp(ls));boundary=bool(sigma<1.001 or sigma>199.8)
    # Recompute objective and local slope; boundaries reported, never extrapolated.
    grad=(f(ls+1e-5)-f(ls-1e-5))/2e-5
    need(boundary or abs(grad)<1e-5,"scale gradient")
    return dict(sigma=sigma,nll=float(opt.fun),boundary=boundary,gradient=float(grad),bouts=int(mask.sum()),individuals=len(set(d["ids"][mask])))
Q90=brentq(lambda q:float(MIX@ndtr(q/SCALES))-.95,0,40)
def control_summary(d,mask,radius):
    out=dict(radius_m=radius,bouts=len(d["ids"]),individuals=len(set(d["ids"])),eligible_bouts=int(mask.sum()),eligible_individuals=len(set(d["ids"][mask])),known_tag_bouts=int(d["known"].sum()),daytime_10_14_bouts=int(((d["phase"]>=10)&(d["phase"]<14)).sum()),fixes=5*len(d["ids"]))
    for kind in ["short","long"]:
        z,_=values(d,np.ones(len(d["ids"]),bool),kind)
        out[kind]={"n":len(z),"raw_abs_quantiles_m":np.quantile(abs(z),[.25,.5,.75,.9,.95,.99]).tolist() if len(z) else [],"signed_median_m":float(np.median(z)) if len(z) else None}
    if supports(d,mask):
        out["fit_short"]=fit_sigma(d,mask,"short")
        out["fit_long"]=fit_sigma(d,mask,"long")
        out["long_short_scale_ratio"]=out["fit_long"]["sigma"]/out["fit_short"]["sigma"]
    else:out["status"]="SUPPORT_STOP"
    return out
def stationary_cv(d,mask):
    ids=d["ids"];uid=sorted(set(ids[mask]),key=v1.digest)
    if len(uid)<8:return {"status":"SUPPORT_STOP","individuals":len(uid),"bouts":int(mask.sum())}
    im={i:k%5 for k,i in enumerate(uid)};ff=np.array([im.get(i,-1) for i in ids]);out=[];stops=[];records=defaultdict(list)
    for f in range(5):
        tr=mask&(ff!=f);te=mask&(ff==f)
        if not supports(d,tr) or not te.any():stops.append({"fold":f,"reason":"support","training_bouts":int(tr.sum())});continue
        need(not set(ids[tr]).intersection(ids[te]),"control split leakage")
        fit=fit_sigma(d,tr,"short")
        if fit["boundary"]:stops.append({"fold":f,"reason":"boundary","fit":fit});continue
        sc={"proxy":fit["sigma"],"15":15.,"30":30.,"60":60.}
        row={"fold":f,"fit":fit,"test_bouts":int(te.sum()),"test_individuals":len(set(ids[te]))}
        for kind in ["short","long"]:
            z,who=values(d,te,kind);v=np.column_stack([nll(z,s) for s in sc.values()]);cv=np.column_stack([abs(z)<=Q90*s for s in sc.values()]);row[kind]={}
            for i in sorted(set(who)):
                m=who==i;records[kind].append((i,v[m].mean(0),cv[m].mean(0)))
            w=v1.wt(who);row[kind]={"nll":dict(zip(sc,(w@v).tolist())),"coverage90":dict(zip(sc,(w@cv).tolist()))}
        out.append(row)
    summ={}
    for k,rec in records.items():
        summ[k]={"nll":dict(zip(["proxy","15","30","60"],np.mean([x[1] for x in rec],axis=0).tolist())),"coverage90":dict(zip(["proxy","15","30","60"],np.mean([x[2] for x in rec],axis=0).tolist()))}
    return {"status":"SCORED" if len(out)==5 else "PARTIAL_OR_STOP","folds":out,"stops":stops,"summary":summ,"coverage_bouts":sum(x["test_bouts"] for x in out)/int(mask.sum())}
def ecef(xy):
    a=np.deg2rad(xy[...,0]);b=np.deg2rad(xy[...,1])
    return 6371000*np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],axis=-1)
def spatial_group(xy):
    xx,yy=Transformer.from_crs(4326,6933,always_xy=True).transform(xy[...,0],xy[...,1])
    rc=np.floor(np.stack([xx,yy],axis=-1)/2000).astype(np.int64)
    return (rc[...,0]+2*rc[...,1])%3
def moving_folds(d):
    ids=d["ids"];uid=sorted(set(ids),key=v1.digest);im={v:i%5 for i,v in enumerate(uid)};f=np.array([im[i] for i in ids])
    sf=spatial_group(d["xy"][:,1]);xyz=ecef(d["xy"])
    ff={"individual":[(f!=i,f==i,None,None) for i in range(5)],"joint":[]}
    for s in range(3):
        loc=sf==s
        if not loc.any():continue
        tree=cKDTree(xyz[loc].reshape(-1,3));dd=tree.query(xyz.reshape(-1,3))[0].reshape(-1,2)
        tr=(~loc)&(dd>500).all(1)
        for i in range(5):ff["joint"].append((tr&(f!=i),loc&(f==i),s,tree))
    old=v2.folds_for(d)
    for k,rows in ff.items():
        need(len(rows)==len(old[k]),"fold count replay")
        for (tr,te,_,_),(a,b) in zip(rows,old[k]):need(np.array_equal(tr,a) and np.array_equal(te,b),"fold replay")
    return ff
def moving_score(d,c):
    ids=d["ids"];ff=moving_folds(d);cx=ecef(c["xy"]);cg=spatial_group(c["xy"]);models=["E","T0","LG30","LGproxy"];out={}
    for mode,folds in ff.items():
        V=np.full((len(ids),4),np.nan);N=V.copy();held=np.zeros(len(ids),bool);rows=[];stops=[]
        for k,(tr,te,s,tree) in enumerate(folds):
            if te.sum()<10 or tr.sum()<50 or len(set(ids[tr]))<5:stops.append({"fold":k,"reason":"moving support","test":int(te.sum())});continue
            cm=np.isin(c["ids"],list(set(ids[tr])))
            if s is not None:
                dd=tree.query(cx.reshape(-1,3))[0].reshape(-1,5)
                cm&=(cg!=s).all(1)&(dd>500).all(1)
            cm=eligible(c,cm)
            if not supports(c,cm):stops.append({"fold":k,"reason":"stationary support","control_bouts":int(cm.sum()),"control_individuals":len(set(c["ids"][cm])),"test":int(te.sum())});continue
            need(not set(c["ids"][cm]).intersection(ids[te]),"held identity in calibration")
            proxy=fit_sigma(c,cm,"short")
            if proxy["boundary"]:stops.append({"fold":k,"reason":"stationary boundary","proxy":proxy,"test":int(te.sum())});continue
            try:
                m=v2.fit(d,tr,2,30);p=v2.fit(d,tr,2,proxy["sigma"])
                a,h,n,_=v2.predict(d,te,2,m);b,h2,n2,_=v2.predict(d,te,2,p)
            except ValueError as e:stops.append({"fold":k,"reason":str(e)[:100],"test":int(te.sum())});continue
            need(np.max(abs(a[:,:2]-b[:,:2]))<1e-10 and np.max(abs(h-h2))<1e-12,"baseline replay")
            need(not (held&te).any(),"double holdout")
            V[te]=np.column_stack([a[:,:2],a[:,4],b[:,4]]);N[te]=np.column_stack([n[:,:2],n[:,4],n2[:,4]]);held[te]=True
            rows.append({"fold":k,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"proxy":proxy})
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":stops,"folds":rows};continue
        u=sorted(set(ids[held]));W=np.array([V[held&(ids==i)].mean(0) for i in u]);Neg=np.array([N[held&(ids==i)].mean(0) for i in u]);actual=np.array([(d["y"][held&(ids==i)]<0).mean() for i in u])
        rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)));g={}
        for j in range(3):
            x=W[:,j]-W[:,3];g[models[j]+"_minus_LGproxy"]={"gain_nats":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(u)}
        cov=float(held.mean());support=(cov==1 if mode=="individual" else cov>=.7 and len(u)>=5)
        def gate(z):return z["gain_nats"]>0 and z["interval"][0]>0 and z["positive"]>=math.ceil(2*len(u)/3)
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","coverage":cov,"pairs":int(held.sum()),"individuals":len(u),"vertical_loss":dict(zip(models,W.mean(0).tolist())),"observed_negative":float(actual.mean()),"predicted_negative":dict(zip(models,Neg.mean(0).tolist())),"gains":g,"folds":rows,"stops":stops,"proxy_gate":bool(support and gate(g["E_minus_LGproxy"]) and gate(g["LG30_minus_LGproxy"]))}
    return out
def shore_geometry(xy,r):
    import shapefile,shapely
    from shapely.geometry import shape,box
    from shapely.ops import transform
    logging.getLogger("shapefile").setLevel(logging.ERROR)
    raw=wall.get(SHORE_URL,180)
    r.update(url=SHORE_URL,archive_sha256=hashlib.sha256(raw).hexdigest(),archive_bytes=len(raw),resolution="h",version="2.3.7")
    need(len(raw)<200_000_000,"archive byte budget")
    lo=xy.min(0)-.05;hi=xy.max(0)+.05
    need(hi[0]-lo[0]<5 and hi[1]-lo[1]<5,"local shoreline scope")
    bb=box(*lo,*hi);layers={};manifest={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=z.namelist()
        for level in range(1,5):
            parts={ext:next(k for k in names if k.endswith(f"/h/GSHHS_h_L{level}.{ext}")) for ext in ["shp","shx","dbf"]}
            files={k:z.read(p) for k,p in parts.items()} # member CRC checked on read
            manifest[str(level)]={k:{"sha256":hashlib.sha256(v).hexdigest(),"bytes":len(v)} for k,v in files.items()}
            rd=shapefile.Reader(**{k:io.BytesIO(v) for k,v in files.items()});pp=[];n=0
            for sh in rd.iterShapes():
                b=sh.bbox
                if b[2]<lo[0] or b[3]<lo[1] or b[0]>hi[0] or b[1]>hi[1]:continue
                geom=shapely.make_valid(shape(sh.__geo_interface__));x=geom.intersection(bb)
                if not x.is_empty:pp.append(x);n+=1
            layers[level]=shapely.union_all(pp);manifest[str(level)]["intersecting_shapes"]=n
    r["members"]=manifest
    l1=layers[1];need(not l1.is_empty and l1.is_valid,"L1 local land geometry")
    final=l1.difference(layers[2]).union(layers[3]).difference(layers[4]);need(final.is_valid,"combined land geometry")
    boundary=shapely.union_all([g.boundary for g in layers.values() if not g.is_empty])
    need(not boundary.is_empty,"no coastline boundary")
    lon,lat=np.median(xy,axis=0);zone=min(60,max(1,int((lon+180)//6)+1));epsg=(32600 if lat>=0 else 32700)+zone
    proj=Transformer.from_crs(4326,epsg,always_xy=True).transform
    xx,yy=proj(xy[:,0],xy[:,1]);dist=shapely.distance(shapely.points(xx,yy),transform(proj,boundary))
    need(np.isfinite(dist).all(),"shore distances")
    inside=shapely.contains_xy(final,xy[:,0],xy[:,1]);in_l1=shapely.contains_xy(l1,xy[:,0],xy[:,1])
    need(not np.any(inside&~in_l1),"hierarchy outside L1")
    labels=np.where(inside,"land",np.where(in_l1,"inland_water","offshore"))
    r["utm_epsg"]=epsg;r["status"]="CLASSIFIED_HISTORICAL_VECTOR"
    return labels,dist
def shoreline(d,old):
    r={"status":"START","scope":"P2023 endpoint and V2 anchor only; not water level measurement"}
    try:
        # Reconstruct exactly the first supported V2 individual fold.
        first=next((tr,te) for tr,te in v2.folds_for(d)["individual"] if te.sum()>=10 and tr.sum()>=50 and len(set(d["ids"][tr]))>=5)
        tr,te=first;ti=np.flatnonzero(te);xy=d["xy"][ti,0];med=np.median(xy,axis=0);j=ti[np.argmin(np.linalg.norm(xy-med,axis=1))]
        m=v2.fit(d,tr,2,30);vel=d["grids"][2]["vel"];off=vel*d["dt"][j]
        cand=v2.geocenter(np.repeat(d["xy"][j,0][None,:],len(vel),axis=0),off);h=m["h"]
        need(abs(2*d["dt"][j]-old["map"]["horizontal_cell_width_m"])<1e-9 and abs(h.sum()-1)<1e-12,"anchor replay")
        coarse,cr=v2.land_labels(cand);r["natural_earth_receipt"]=cr
        if cr.get("status")=="COARSE_LABEL_ONLY":
            mass={k:float(h[coarse==k].sum()) for k in sorted(set(coarse))}
            r["old_coarse_mass"]=mass;err=max(abs(mass.get(k,0)-v) for k,v in old["map"]["land_mass"].items());r["old_mass_replay_error"]=err
            need(err<1e-10,"anchor coarse probability replay")
        qxy=np.vstack([d["xy"][:,1],cand]);sr={};r["shore_source"]=sr
        lab,dist=shore_geometry(qxy,sr);n=len(d["ids"]);out=[]
        for threshold in [500,100,1000]:
            labels=np.where(dist<=threshold,"coastal_uncertain",lab);a=labels[:n];b=labels[n:];rec={"buffer_m":threshold,"endpoint_classes":{},"candidate_mass":{}}
            for k in ["land","offshore","inland_water","coastal_uncertain"]:
                mask=a==k;rec["candidate_mass"][k]=float(h[b==k].sum())
                rec["endpoint_classes"][k]={"pairs":int(mask.sum()),"fraction":float(mask.mean()),"individuals":len(set(d["ids"][mask])),"negative_fraction_DEM":float((d["y"][mask]<0).mean()) if mask.any() else None}
            need(abs(sum(rec["candidate_mass"].values())-1)<1e-12,"shore mass")
            mask=a=="offshore"
            if mask.any():
                z=d["y"][mask]+d["ground"][mask,1];g=d["ground"][mask,1]
                rec["offshore_zero_orthometric_scenario"]={"pairs":int(mask.sum()),"DEM_reference_quantiles_m":np.quantile(g,[0,.05,.5,.95,1]).tolist(),"mean_abs_reference_shift_m":float(np.mean(abs(g))),"negative_fraction_before":float(np.mean(d["y"][mask]<0)),"negative_fraction_after":float(np.mean(z<0))}
            out.append(rec)
        r["settings"]=out;r["status"]="SHORE_REFERENCE_AUDIT_COMPLETE"
    except Exception as e:r.update(status="SHORE_SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:180])
    return r
def selftest():
    rng=np.random.default_rng(53);n=10000;sig=18.;a=rng.normal(size=n)*sig*np.where(rng.random(n)<.1,4,1);b=rng.normal(size=n)*sig*np.where(rng.random(n)<.1,4,1);z=b-a
    d={"ids":np.repeat(np.arange(10).astype(str),n//20),"short":z.reshape(-1,2)}
    p=fit_sigma(d,np.ones(n//2,bool),"short");need(abs(p["sigma"]-sig)<2,"known error recovery")
    # Exact five-fix test including excluded row and a height outlier that remains selected.
    groups={("a","tag"):[(i*60.,1.,1.,float(i*100)) for i in range(5)]+[(300.,np.nan,np.nan,np.nan)]+[(360+i*60.,1.,1.,float(i)) for i in range(5)]}
    c=stationary(groups,60,3,50);need(len(c["ids"])==2 and c["short"][0,0]==100 and c["long"][0]==400,"stationary no height selection")
    need(abs(float(MIX@ndtr(Q90/SCALES))-.95)<1e-12,"interval")
    return {"synthetic_true_sigma":sig,"synthetic_estimated_sigma":p["sigma"],"difference_90_abs_multiple":float(Q90),"no_height_selection_check":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=PANEL_NAMES,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"panel":a.panel,"status":"START","not_absolute_height_calibration":True}
    try:
        r["synthetic"]=selftest();groups,lag,tol=read_source(a.panel,r)
        cc={x:stationary(groups,lag,tol,x) for x in [50,25,100]}
        r["stationary"]=[control_summary(c,eligible(c,np.ones(len(c["ids"]),bool)),x) for x,c in cc.items()]
        c=cc[50];cm=eligible(c,np.ones(len(c["ids"]),bool));r["control_cv"]=stationary_cv(c,cm)
        r["moving_transfer"]={"status":"STATIONARY_SUPPORT_STOP"}
        if supports(c,cm) or a.panel=="phyllostomus_2023":
            sr={};d,status=v2.prep(a.panel,sr);r["moving_source_replay"]={"status":status,"eligible_pairs":sr.get("eligible_pairs"),"eligible_individuals":sr.get("eligible_individuals"),"exact_counts":sr.get("height_reference_diagnostics",{}).get("exact_counts"),"source_sha256":sr.get("raw_sha256")}
            if d is not None:
                old=json.loads((v1.HERE/("v2_"+a.panel+"_receipt.json")).read_text())
                need(len(d["ids"])==old["eligible_pairs"] and len(set(d["ids"]))==old["eligible_individuals"] and sr["height_reference_diagnostics"]["exact_counts"]==old["height_reference_diagnostics"]["exact_counts"] and sr["raw_sha256"]==old["raw_sha256"],"V2 moving source replay")
                if supports(c,cm):r["moving_transfer"]=moving_score(d,c)
                if a.panel=="phyllostomus_2023":r["shoreline"]=shoreline(d,old)
        r["status"]="V3_AUDIT_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    v1.write(a.out/"receipt.json",r);print("GPS_3D_V3_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
