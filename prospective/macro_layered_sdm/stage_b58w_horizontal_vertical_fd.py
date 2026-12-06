"""B58W: assumption-sensitive geographic FD readout, no new empirical fit."""
import hashlib,io,json,sys,zipfile,math,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import rankdata
import rasterio
from affine import Affine
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
receipts={};audit={}
def req(ok,m):
    if not bool(ok):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def recover(file,pin,ns):
    raw=(ROOT/file).read_bytes();req(sha(raw)==pin,file+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,file+" CRC");out={}
        for n in ns:
            h=[k for k in z.namelist() if k.endswith(n)];req(len(h)==1,n+" unique");out[n]=z.read(h[0])
    receipts[file]={"archive_sha256":pin,"members":{k:sha(v) for k,v in out.items()}}
    return out
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
def close(name,x,y,tol=1e-8):
    a,b=np.asarray(x,float),np.asarray(y,float)
    req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),name+" shape/NA")
    req(np.isfinite(a[~np.isnan(a)]).all() and np.isfinite(b[~np.isnan(b)]).all(),name+" finite")
    e=float(np.max(np.abs(a[~np.isnan(a)]-b[~np.isnan(b)]),initial=0))
    req(e<=tol,name+" difference "+str(e));audit[name]=max(e,audit.get(name,0.))
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def divide(a,b):
    return np.divide(a,b,out=np.full(np.broadcast_shapes(np.shape(a),np.shape(b)),np.nan),where=np.asarray(b)>0)
V=recover("atlas.zip","61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",["global_native_parent_atlas.csv.gz","forest_two_band_scenarios.csv.gz","forest_foliage_profiles.csv.gz","archived_B48_paired_map_scenarios.csv.gz","result.json","release_verification.json"])
R=recover("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
T=recover("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","result.json"])
req(json.loads(V["release_verification.json"])["status"]=="PASS","verified atlas")
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as r:
    names=r["names"];fam=r["family"];gen=r["genus"];tr=r["transform"];shape=tuple(r["shape"]);M0=np.unpackbits(r["packed"],axis=1,count=51120).astype(bool)
    req(shape==(142,360) and int(r["epsg"])==6933,"exact native grid")
req(len(names)==1141 and M0.sum()==335117 and M0.any(0).sum()==15206,"range counts")
G=csv(V["global_native_parent_atlas.csv.gz"],compression="gzip").set_index("parent_id")
D=csv(V["forest_foliage_profiles.csv.gz"],compression="gzip").sort_values("parent_id").reset_index(drop=True)
S=csv(V["forest_two_band_scenarios.csv.gz"],compression="gzip",keep_default_na=False,na_values=[""])
req(set(S.scenario)=={"WL","weak_WL","reverse_WL","AR","null"},"literal scenario labels")
req(len(D)==3774 and D.parent_id.is_unique and len(S)==56610 and not S.duplicated(["parent_id","scenario","K"]).any(),"atlas identity")
fp=D.parent_id.to_numpy(int);req(np.array_equal(fp,D.row*360+D.col),"native parent keys")
req(set(fp)<=set(G.index),"all forest cells")
N=M0[:,fp].sum(0);close("mapped richness",N,G.loc[fp,"mapped_richness"])
v=csv(T["fine_trait_mapping.csv"]).set_index("species").loc[names]
req(np.array_equal(v.family,fam) and np.array_equal(v.genus,gen),"source taxonomy")
z=v[["AR","WL_N_m2"]].to_numpy(float);good=np.isfinite(z).all(1)&(z>0).all(1)
req(good.sum()==264,"complete physical roster")
z=np.log(z[good]);sc=json.loads(T["result.json"])["source"]["scales"]["physical"]
close("source trait mean",z.mean(0),sc["mean_log"]);close("source trait SD",z.std(0),sc["sd_log"])
z=(z-z.mean(0))/z.std(0);M=M0[good][:,fp].T.astype(float);n=M.sum(1);W=M/np.maximum(n,1)[:,None]
coverage=divide(n,N)
close("physical count",n,G.loc[fp,"physical_known_richness"])
close("physical coverage",coverage,G.loc[fp,"physical_coverage"])
mu=W@z;center=z[None,:,:]-mu[:,None,:]
Q=2*np.einsum("ij,ijk->i",W,center**2);Q=np.where(n>0,np.maximum(Q,0.),np.nan)
close("atlas horizontal FD",Q,G.loc[fp,"physical_rao_Q"])
D["mapped_richness"]=N;D["known_wing"]=n.astype(int);D["wing_coverage"]=coverage;D["horizontal_Q"]=Q
def reference(z,labels):
    out=np.zeros_like(z)
    for k in sorted(set(labels)):out[labels==k]=z[labels==k].mean(0)
    return out
rf=reference(z,fam[good]);rg=reference(z,gen[good]);parts=[rf,rg-rf,z-rg]
centers=[p[None,:,:]-(W@p)[:,None,:] for p in parts]
hc=np.column_stack([2*np.einsum("ij,ijk,ijk->i",W,c,center) for c in centers]);hc[n==0]=np.nan
close("horizontal lineage closure",hc.sum(1),Q)
D[["Q_family","Q_genus_within_family","Q_species_within_genus"]]=hc
scenarios={"WL":(1,1.),"weak_WL":(1,.5),"reverse_WL":(1,-1.),"AR":(0,1.),"null":(1,0.)}
nonnull=["WL","weak_WL","reverse_WL","AR"]
calc={}
for sn,(ax,beta) in scenarios.items():
    logits=beta*z[:,ax];q=expit(logits);m=W@q;C=np.einsum("ij,ijk,j->ik",W,center,q)
    den=m*(1-m);B=divide(2*(C*C).sum(1),den);frac=divide(B,Q)
    up=M@q;down=n-up;muU=divide(M@(q[:,None]*z),up[:,None]);muL=divide(M@((1-q)[:,None]*z),down[:,None])
    qU=np.maximum(2*(divide(M@(q*(z*z).sum(1)),up)-(muU*muU).sum(1)),0)
    qL=np.maximum(2*(divide(M@((1-q)*(z*z).sum(1)),down)-(muL*muL).sum(1)),0)
    vc=[]
    for p in centers:
        c=np.einsum("ij,ijk,j->ik",W,p,q);vc.append(divide(2*(c*C).sum(1),den))
    vc=np.column_stack(vc)
    close(sn+" vertical lineage closure",vc.sum(1),B)
    close(sn+" FD total closure",m*qU+(1-m)*qL+B,Q)
    frac=np.where(Q>1e-12,frac,np.nan)
    ans={"nominal_B":B,"nominal_fraction":frac,"m":np.where(n>0,m,np.nan),"C":C,"qU":qU,"qL":qL,"vertical_parts":vc,"K":{}}
    prev=None
    for K in [1.,2.,4.]:
        p=S[(S.scenario==sn)&(S.K==K)].sort_values("parent_id");req(np.array_equal(fp,p.parent_id),"saved scenario rows "+sn+" K="+str(K)+" n="+str(len(p)))
        close(sn+str(K)+" known upper",up,p.known_nominal_upper_mass);close(sn+str(K)+" known lower",down,p.known_nominal_lower_mass)
        close(sn+str(K)+" total",Q,p.known_wing_FD_total)
        close(sn+str(K)+" upper FD",qU,p.known_wing_FD_upper);close(sn+str(K)+" lower FD",qL,p.known_wing_FD_lower)
        close(sn+str(K)+" fraction",frac,p.known_between_fraction)
        l=expit(logits-np.log(K));h=expit(logits+np.log(K))
        close(sn+str(K)+" mass lower",M@l,p.known_upper_mass_lower);close(sn+str(K)+" mass upper",M@h,p.known_upper_mass_upper)
        coeff=W[:,:,None]*center
        cmin=np.sum(np.where(coeff>=0,coeff*l[None,:,None],coeff*h[None,:,None]),axis=1)
        cmax=np.sum(np.where(coeff>=0,coeff*h[None,:,None],coeff*l[None,:,None]),axis=1)
        ml=W@l;mh=W@h
        denlo=np.minimum(ml*(1-ml),mh*(1-mh));denhi=np.where((ml<=.5)&(mh>=.5),.25,np.maximum(ml*(1-ml),mh*(1-mh)))
        numlo=2*(np.maximum(np.maximum(cmin,-cmax),0)**2).sum(1);numhi=2*(np.maximum(abs(cmin),abs(cmax))**2).sum(1)
        lo=divide(divide(numlo,denhi),Q);hi=np.minimum(1,divide(divide(numhi,denlo),Q))
        lo[~(Q>1e-12)]=np.nan;hi[~(Q>1e-12)]=np.nan
        ok=Q>1e-12
        req(np.all(lo[ok]<=frac[ok]+1e-9) and np.all(hi[ok]>=frac[ok]-1e-9),"nominal inside envelope")
        if K==1:close(sn+" K1 lower",lo,frac);close(sn+" K1 upper",hi,frac)
        if prev is not None:req(np.all(lo[ok]<=prev[0][ok]+1e-10) and np.all(hi[ok]>=prev[1][ok]-1e-10),"nested intervals")
        prev=lo,hi
        ans["K"][K]={"lo":lo,"hi":hi,"cmin":cmin,"cmax":cmax}
    calc[sn]=ans
close("reverse WL fraction",calc["reverse_WL"]["nominal_fraction"],calc["WL"]["nominal_fraction"])
close("reverse WL covariance",-calc["reverse_WL"]["C"],calc["WL"]["C"])
# Fixed support definitions, all determined by trait availability rather than sorting outcome.
arms={}
for tag,nmin,cmin in [("primary",5,.25),("coverage50",5,.50),("known10",10,.25)]:
    ok=(n>=nmin)&(coverage>=cmin)&(Q>1e-12);rr={}
    for g,sub in D.groupby("region"):
        j=sub.index.to_numpy();jj=j[ok[j]];b=np.unique(D.loc[jj,"row"].to_numpy(int)//5*1000+D.loc[jj,"col"].to_numpy(int)//5)
        rr[g]={"candidate_cells":len(jj),"blocks5":len(b),"admitted":bool(len(jj)>=100 and len(b)>=10)}
    keep=ok&D.region.isin([g for g,v in rr.items() if v["admitted"]]).to_numpy()
    arms[tag]=(keep,rr,False)
arms["equal_cell"]=(arms["primary"][0],arms["primary"][1],True)
def weights(d,equal=False):
    if equal:return np.ones(len(d))/len(d)
    a=d.reset_index(drop=True);w=np.zeros(len(a))
    for g,q in a.groupby("region"):
        b=q.row.to_numpy(int)//5*1000+q.col.to_numpy(int)//5;_,iv,ct=np.unique(b,return_inverse=True,return_counts=True)
        w[q.index]=1/(a.region.nunique()*len(ct)*ct[iv])
    close("weights",np.array([w.sum()]),np.array([1.]))
    return w
def rho(a,b,w):
    # Suppress rank correlations of purely floating-point cancellation residuals.
    a,b=np.asarray(a,float),np.asarray(b,float)
    if np.ptp(a)<=1e-12 or np.ptp(b)<=1e-12:return None
    x=rankdata(a);y=rankdata(b);x=x-w@x;y=y-w@y
    den=np.sqrt((w@(x*x))*(w@(y*y)))
    return float(w@(x*y)/den) if den>1e-12 else None
def top(v,ids):
    k=int(math.ceil(.1*len(v)));ix=np.lexsort((ids,-v))[:k]
    return set(ix.tolist()),int(np.sum(abs(v-v[ix[-1]])<=1e-12)),k
def jacc(a,b):return len(a&b)/len(a|b) if a or b else None
def rank_bounds(lo,hi):
    # Conservative sufficient guarantee and necessary possibility, with ties treated against guarantees.
    k=int(math.ceil(.1*len(lo)));u=np.sort(hi);l=np.sort(lo)
    guaranteed=(len(lo)-np.searchsorted(u,lo-1e-12,side="left")-1)<k
    possible=(len(lo)-np.searchsorted(l,hi+1e-12,side="right"))<k
    req((~guaranteed|possible).all(),"guaranteed subset possible")
    return guaranteed,possible,k
def vector(v):
    a=np.asarray(v,float)
    return [float(x) for x in a]
def summarize(ix,eq=False):
    d=D.iloc[ix];w=weights(d,eq);qq=Q[ix];ids=fp[ix];qtop,tie,k=top(qq,ids)
    ht=hc[ix];hs=w@ht;out={"cells":len(ix),"regions":d.region.nunique(),"taxa":int(M[ix].any(0).sum()),"mean_coverage":float(w@coverage[ix]),"horizontal_Q":float(w@qq),
        "horizontal_lineage_allocation":vector(hs/(w@qq)),"horizontal_top10_cells":k,"horizontal_boundary_ties":tie,
        "foliage_Q_rho":{"within_entropy":rho(d.within_entropy,qq,w),"between_js":rho(d.between_js,qq,w)},"scenarios":{}}
    top_frac={};top_B={}
    for sn,a in calc.items():
        f=a["nominal_fraction"][ix];b=a["nominal_B"][ix];vc=w@a["vertical_parts"][ix]
        res={"Q":float(w@qq),"between_B":float(w@b),"fraction":float(w@f),"known_upper_fraction":float(w@a["m"][ix]),
             "upper_Q":float(w@a["qU"][ix]),"lower_Q":float(w@a["qL"][ix]),
             "rho_Q_B":rho(qq,b,w),"rho_Q_fraction":rho(qq,f,w),
             "rho_foliage_fraction":{"within_entropy":rho(d.within_entropy,f,w),"between_js":rho(d.between_js,f,w)},
             "lineage_allocation":vector(vc/(w@b)) if w@b>1e-12 else None,"K":{}}
        if sn!="null":
            ft,tf,_=top(f,ids);bt,tb,_=top(b,ids);top_frac[sn]=ft;top_B[sn]=bt
            res.update(horizontal_fraction_hotspot_jaccard=jacc(qtop,ft),horizontal_absolute_hotspot_jaccard=jacc(qtop,bt),fraction_boundary_ties=tf,absolute_boundary_ties=tb)
        for K,z in a["K"].items():
            l=z["lo"][ix];h=z["hi"][ix]
            zz={"mean_lower":float(w@l),"mean_upper":float(w@h),"width":float(w@(h-l)),
                "AR_strict_positive":float(w@(z["cmin"][ix,0]>1e-12)),"AR_strict_negative":float(w@(z["cmax"][ix,0]<-1e-12)),
                "WL_strict_positive":float(w@(z["cmin"][ix,1]>1e-12)),"WL_strict_negative":float(w@(z["cmax"][ix,1]<-1e-12))}
            if sn!="null" or K>1:
                g,p,_=rank_bounds(l,h);zz.update(guaranteed_top10=int(g.sum()),not_excluded_top10=int(p.sum()),
                   horizontal_top10_guaranteed=int(g[list(qtop)].sum()),horizontal_top10_not_excluded=int(p[list(qtop)].sum()))
            res["K"][str(int(K))]=zz
        out["scenarios"][sn]=res
    out["nominal_concordance"]={"pairwise_fraction_rho":{a+"__"+b:rho(calc[a]["nominal_fraction"][ix],calc[b]["nominal_fraction"][ix],w) for a,b in itertools.combinations(nonnull,2)},
        "pairwise_fraction_top10_jaccard":{a+"__"+b:jacc(top_frac[a],top_frac[b]) for a,b in itertools.combinations(nonnull,2)},
        "fraction_top10_intersection":len(set.intersection(*top_frac.values())),"fraction_top10_union":len(set.union(*top_frac.values())),
        "absolute_top10_intersection":len(set.intersection(*top_B.values())),"absolute_top10_union":len(set.union(*top_B.values())),
        "horizontal_in_all_fraction_top10":len(qtop&set.intersection(*top_frac.values()))}
    out["multi_scenario_envelopes"]={}
    for names,tag in [(nonnull,"nonnull"),(list(calc),"including_null")]:
        out["multi_scenario_envelopes"][tag]={}
        for K in [1.,2.,4.]:
            lo=np.min([calc[s]["K"][K]["lo"][ix] for s in names],axis=0);hi=np.max([calc[s]["K"][K]["hi"][ix] for s in names],axis=0)
            gg,pp,kk=rank_bounds(lo,hi)
            out["multi_scenario_envelopes"][tag][str(int(K))]={"mean_lower":float(w@lo),"mean_upper":float(w@hi),"mean_width":float(w@(hi-lo)),
                "guaranteed_top10":int(gg.sum()),"not_excluded_top10":int(pp.sum()),"horizontal_top10_guaranteed":int(gg[list(qtop)].sum()),"horizontal_top10_not_excluded":int(pp[list(qtop)].sum())}
    return out
out={"stage":"B58W","height_calibrated":False,"empirical_hypothesis_scores":False,"source_receipts":receipts,"arms":{}}
for tag,(keep,rr,eq) in arms.items():
    ix=np.flatnonzero(keep);a={"support":rr,"status":"COMPUTED" if len(ix) else "SUPPORT_STOP"}
    if len(ix):
        a["summary"]=summarize(ix,eq)
        a["regions"]={g:summarize(np.flatnonzero(keep&(D.region.to_numpy()==g)),eq) for g in sorted(set(D.region[keep]))}
    out["arms"][tag]=a
    if len(ix):
        h=a["summary"]
        print("B58W_ARM",tag,dump({"cells":h["cells"],"taxa":h["taxa"],"regions":h["regions"],"mean_coverage":h["mean_coverage"],"horizontal_Q":h["horizontal_Q"],
            "horizontal_lineage":h["horizontal_lineage_allocation"],"scenarios":h["scenarios"],"nominal_concordance":h["nominal_concordance"],"envelopes":h["multi_scenario_envelopes"]}),flush=True)
# Preserve older paired-map readout on its own support, one fixed K1 nominal per original scenario.
old=csv(V["archived_B48_paired_map_scenarios.csv.gz"],compression="gzip")
req(len(old)==444960,"B48 original archive")
# The original columns are explicit B48 schema. Compare only paired region-parent support.
bm=old[(old.support=="primary")&(old.K==1)&old.scenario.isin(["primary","weak","reverse","AR"])].copy()
pa={}
for sn,q in bm.groupby("scenario"):
    a=q[q.source=="PHYLACINE"].set_index(["region","parent_id"]);b=q[q.source=="MDD"].set_index(["region","parent_id"])
    req(a.index.is_unique and b.index.is_unique and set(a.index)==set(b.index),"B48 paired keys")
    b=b.loc[a.index];x=a.nominal_between_fraction.to_numpy();y=b.nominal_between_fraction.to_numpy()
    n=len(x);w=np.ones(n)/n;ids=np.arange(n);tx,_,_=top(x,ids);ty,_,_=top(y,ids)
    pa[sn]={"cells":n,"map_source_fraction_rho":rho(x,y,w),"map_source_top10_jaccard":jacc(tx,ty)}
out["archived_B48_map_source_sensitivity"]=pa
print("B58W_MAP_SOURCE",dump(pa),flush=True)
# Save all primary cell metrics and scenario envelopes, not raw species maps.
keep=arms["primary"][0];ix=np.flatnonzero(keep);d=D.iloc[ix].copy().reset_index(drop=True)
d["weight"]=weights(d)
for sn,a in calc.items():
    d[sn+"_fraction"]=a["nominal_fraction"][ix];d[sn+"_absolute_B"]=a["nominal_B"][ix]
    for K,u in a["K"].items():
        d[f"{sn}_K{int(K)}_lower"]=u["lo"][ix];d[f"{sn}_K{int(K)}_upper"]=u["hi"][ix]
for K in [1.,2.,4.]:
    lo=np.min([calc[s]["K"][K]["lo"][ix] for s in nonnull],axis=0);hi=np.max([calc[s]["K"][K]["hi"][ix] for s in nonnull],axis=0)
    g,p,_=rank_bounds(lo,hi)
    d[f"nonnull_K{int(K)}_lower"]=lo;d[f"nonnull_K{int(K)}_upper"]=hi;d[f"nonnull_K{int(K)}_width"]=hi-lo
    d[f"nonnull_K{int(K)}_top10_status"]=np.where(g,2,np.where(p,1,0))
qtop,_,_=top(d.horizontal_Q.to_numpy(),d.parent_id.to_numpy());d["horizontal_top10"]=0;d.loc[list(qtop),"horizontal_top10"]=1
d.to_csv(OUT/"primary_FD_geography.csv.gz",index=False,compression={"method":"gzip","mtime":0})
D[["parent_id","region","mapped_richness","known_wing","wing_coverage","horizontal_Q"]].assign(**{k:v[0] for k,v in arms.items()}).to_csv(OUT/"support.csv",index=False)
cols=["horizontal_Q","WL_fraction","AR_fraction","nonnull_K2_width","nonnull_K2_top10_status","horizontal_top10"]
grid=np.full((len(cols),51120),-9999.,np.float32)
for j,k in enumerate(cols):grid[j,d.parent_id.to_numpy(int)]=d[k].to_numpy(np.float32)
grid=grid.reshape((len(cols),)+shape);file=OUT/"horizontal_vertical_FD_scenarios.tif"
with rasterio.open(file,"w",driver="GTiff",width=360,height=142,count=len(cols),dtype="float32",crs="EPSG:6933",transform=Affine(*tr),nodata=-9999.,compress="deflate") as f:
    f.write(grid);f.update_tags(calibrated_height="false",scope="matched known wing traits; conditional scenarios; top10 status 0 excluded,1 not excluded,2 guaranteed")
    for i,k in enumerate(cols,1):f.set_band_description(i,k)
with rasterio.open(file) as f:req(np.array_equal(f.read(),grid) and f.crs.to_epsg()==6933 and f.descriptions==tuple(cols),"GIS readback")
audit["raster_readback"]=0.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,2,figsize=(13,7.4),constrained_layout=True)
for a,j,t in zip(ax.flat,[0,1,2,3],["Horizontal wing FD (mapped known taxa)","Vertical sorting fraction — WL scenario","Vertical sorting fraction — AR scenario","Non-null scenario + K=2 envelope width"]):
    v=np.where(grid[j]==-9999,np.nan,grid[j]);im=a.imshow(v,interpolation="nearest");a.set_title(t,fontsize=10);a.set_xticks([]);a.set_yticks([]);fig.colorbar(im,ax=a,shrink=.75)
fig.suptitle("B58W | Assumption-sensitive macro FD geography; not observed flight height")
fig.savefig(OUT/"FD_geography_overview.png",dpi=180);plt.close(fig)
out["audit"]=audit;out["raster"]={"bands":cols,"sha256":sha(file.read_bytes())}
save(OUT/"result.json",out)
print("B58W_AUDIT",dump(audit),flush=True)
print("B58W_DONE",flush=True)
