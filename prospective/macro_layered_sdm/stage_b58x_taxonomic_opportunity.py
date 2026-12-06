"""B58X: taxonomic opportunity and observed trait disparity in mapped species pools.
No height, occupancy, or causal inference. Exact source and saved-support replay.
"""
import io,json,hashlib,sys,zipfile,itertools,math
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from affine import Affine
from scipy.spatial.distance import cdist
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
NNULL=1999;SEED=20261206
receipts={};audit={}
def req(x,msg):
    if not bool(x):raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def load(f,pin,names):
    raw=(ROOT/f).read_bytes();req(sha(raw)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,f+" CRC");o={}
        for n in names:
            h=[v for v in z.namelist() if v.endswith(n)];req(len(h)==1,n+" unique")
            o[n]=z.read(h[0])
    receipts[f]={"archive_sha256":pin,"members":{k:sha(v) for k,v in o.items()}}
    return o
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def close(k,a,b,tol=1e-9):
    a,b=np.asarray(a,float),np.asarray(b,float)
    req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),k+" shape/NA")
    ok=~np.isnan(a);req(np.isfinite(a[ok]).all() and np.isfinite(b[ok]).all(),k+" finite")
    e=float(np.max(np.abs(a[ok]-b[ok]),initial=0));req(e<=tol,k+" "+str(e))
    audit[k]=max(e,audit.get(k,0.))
def ratio(a,b):return float(a/b) if b>1e-14 else None
V=load("atlas.zip","61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",["global_native_parent_atlas.csv.gz","result.json","release_verification.json"])
W=load("b58w.zip","2c6098b59517f08fc53c87f865b33e6837d68a1588a28aeb3d3fd7a42a047ed0",["support.csv","primary_FD_geography.csv.gz","result.json"])
R=load("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
T=load("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","result.json"])
req(json.loads(V["release_verification.json"])["status"]=="PASS","B58V verified")
old=json.loads(W["result.json"]);req(old["release_correction"]["summary_objects_corrected"]==23,"B58W verified")
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as a:
    names=a["names"];fam0=a["family"];gen0=a["genus"];tr=a["transform"];shape=tuple(a["shape"])
    req(shape==(142,360) and int(a["epsg"])==6933,"original range grid")
    M0=np.unpackbits(a["packed"],axis=1,count=51120).astype(bool)
req(len(names)==1141 and len(set(names))==1141 and M0.shape==(1141,51120) and M0.sum()==335117 and M0.any(0).sum()==15206,"range counts")
a=csv(T["fine_trait_mapping.csv"]).set_index("species").loc[names]
req(np.array_equal(a.family,fam0) and np.array_equal(a.genus,gen0),"exact taxonomy")
z=a[["AR","WL_N_m2"]].to_numpy(float);known=np.isfinite(z).all(1)&(z>0).all(1)
req(known.sum()==264,"physical trait roster");z=np.log(z[known])
scale=json.loads(T["result.json"])["source"]["scales"]["physical"]
close("trait mean",z.mean(0),scale["mean_log"]);close("trait sd",z.std(0),scale["sd_log"])
z=(z-z.mean(0))/z.std(0);fam=fam0[known];gen=gen0[known];names=names[known]
req(all(len(set(fam[gen==g]))==1 for g in set(gen)),"genus-family nesting")
D=csv(V["global_native_parent_atlas.csv.gz"],compression="gzip").sort_values("parent_id").reset_index(drop=True)
req(len(D)==15213 and D.parent_id.is_unique,"atlas keys")
ids=D.parent_id.to_numpy(int);req(np.array_equal(ids,D.row.to_numpy(int)*360+D.col.to_numpy(int)),"native keys")
N=M0[:,ids].sum(0);M=M0[known][:,ids].T.astype(float);n=M.sum(1);P=M/np.maximum(n,1)[:,None]
cov=np.divide(n,N,out=np.full(len(n),np.nan),where=N>0)
close("all mapped richness",N,D.mapped_richness);close("all known counts",n,D.physical_known_richness);close("all coverage",cov,D.physical_coverage)
S=csv(W["support.csv"]);prior=csv(W["primary_FD_geography.csv.gz"],compression="gzip")
req(len(S)==3774 and S.parent_id.is_unique and len(prior)==3209 and prior.parent_id.is_unique,"forest support")
req(set(S.loc[S.primary,"parent_id"])==set(prior.parent_id),"primary frozen key replay")
regions=["Europe","North_America","East_Asia","South_America","Africa","Australasia"]
labels=["BF","BG","WG"];axes=["joint","AR","WL"]
dist=np.stack([cdist(z[:,[j]],z[:,[j]],metric="sqeuclidean") for j in range(2)])
dist=np.concatenate([dist.sum(0,keepdims=True),dist],axis=0)
samef=fam[:,None]==fam[None,:];sameg=gen[:,None]==gen[None,:];diag=np.eye(len(z),dtype=bool)
masks=np.stack([~samef,samef&~sameg,sameg&~diag])
req(np.array_equal(masks.sum(0),(~diag).astype(int)),"exact category partition")
# Global class means, ordered distinct species.
global_d=np.array([[float(d[k].mean()) for k in masks] for d in dist])
def expected(active):
    # Genus-pair repertoire averages; for same genus use distinct species.
    gs=sorted(set(gen[active]));gix={g:j for j,g in enumerate(gs)}
    counts=[];means=[];second=[]
    for g in gs:
        v=z[active&(gen==g)];counts.append(len(v));means.append(v.mean(0));second.append((v*v).mean(0))
    counts=np.array(counts);means=np.array(means);second=np.array(second)
    q=second[:,None,:]+second[None,:,:]-2*means[:,None,:]*means[None,:,:]
    q=np.maximum(q,0.)
    for j,k in enumerate(counts):
        q[j,j,:]=q[j,j,:]*k/(k-1) if k>=2 else 0.
    jj=np.array([gix.get(g,0) for g in gen])
    out=q[jj[:,None],jj[None,:]].transpose(2,0,1)
    valid=active[:,None]&active[None,:]
    out=np.where(valid[None,:,:],out,0.)
    out[:,diag]=0.
    return np.concatenate([out.sum(0,keepdims=True),out],axis=0)
E0=expected(np.ones(len(z),bool))
# Independent explicit pair check of genus means for each genus pair.
for i,g in enumerate(sorted(set(gen))):
    a0=np.flatnonzero(gen==g)
    if len(a0)>1:
        d0=dist[:,a0[:,None],a0[None,:]];v=d0.sum((1,2))/(len(a0)*(len(a0)-1))
        close("global distinct genus repertoire",E0[:,a0[0],a0[1]],v)
    for h in sorted(set(gen))[i+1:]:
        b0=np.flatnonzero(gen==h)
        close("global cross genus repertoire",E0[:,a0[0],b0[0]],dist[:,a0[:,None],b0[None,:]].mean((1,2)))
# Cell-level nonnegative observed partitions; self-pairs retained only as zero mass/distance.
op=np.column_stack([np.sum((P@k.astype(float))*P,axis=1) for k in masks])
Q=np.stack([np.column_stack([np.sum((P@(d*k))*P,axis=1) for k in masks]) for d in dist],axis=1)
close("opportunity mass",op.sum(1)[n>0],1-1/n[n>0])
close("joint axis identity",Q[:,0,:],Q[:,1:,:].sum(1))
close("atlas Rao Q",Q[:,0,:].sum(1)[n>0],D.physical_rao_Q.to_numpy()[n>0])
# Direct species-pair summation independent of matrix expression, 50 deterministic cells.
vv=np.flatnonzero(n>=5);checks=0
for j in vv[np.linspace(0,len(vv)-1,50,dtype=int)]:
    k=np.flatnonzero(M[j]);q=np.zeros((3,3));o=np.zeros(3)
    for i,t in itertools.combinations(k,2):
        g=0 if fam[i]!=fam[t] else (1 if gen[i]!=gen[t] else 2)
        d=(z[i]-z[t])**2
        q[:,g]+=2*np.r_[d.sum(),d]/len(k)**2;o[g]+=2/len(k)**2
    close("direct cell pair FD",q,Q[j]);close("direct pair opportunity",o,op[j]);checks+=1
# Exhaustive toy finite-population verification of within-genus expectation.
toy=np.array([[0.,1.],[2.,0.],[4.,3.]])
td=cdist(toy,toy,"sqeuclidean");tg=np.array([[0.,.1,.03],[.1,0.,.07],[.03,.07,0.]])
v=[np.sum(tg*td[np.ix_(p,p)]) for p in itertools.permutations(range(3))]
close("toy exact null mean",np.array([np.mean(v)]),np.array([tg.sum()*td.sum()/6]))
def ww(d,grain=5,equal=False):
    if equal:return np.ones(len(d))/len(d)
    d=d.reset_index(drop=True);w=np.zeros(len(d))
    for g,q in d.groupby("region"):
        b=q.row.to_numpy(int)//grain*1000+q.col.to_numpy(int)//grain;_,iv,cnt=np.unique(b,return_inverse=True,return_counts=True)
        w[q.index]=1/(d.region.nunique()*len(cnt)*cnt[iv])
    close("weights",np.array([w.sum()]),np.array([1.]))
    return w
# Fixed B58W forest arms; global extension uses original geographic windows.
lookup=D.set_index("parent_id").index
ixmap={p:i for i,p in enumerate(ids)}
arms={}
for tag,expected_n in [("primary",3209),("coverage50",1642),("known10",2845),("equal_cell",3209)]:
    d=S[S[tag]].copy();req(len(d)==expected_n,"frozen "+tag)
    ii=np.array([ixmap[p] for p in d.parent_id]);d=d[["parent_id","region"]].merge(D[["parent_id","row","col"]],on="parent_id",validate="one_to_one")
    req(np.array_equal(ids[ii],d.parent_id),"forest order")
    close(tag+" prior Q",Q[ii,0,:].sum(1),S.loc[S[tag],"horizontal_Q"])
    arms[tag]=(ii,d,5,tag=="equal_cell")
k=(N>0)&(n>=5)&(cov>=.25)&(Q[:,0,:].sum(1)>1e-12)&D.range_window.isin(regions).to_numpy()
global_support={}
for g in regions:
    j=np.flatnonzero(k&(D.range_window==g).to_numpy())
    b=np.unique(D.row.to_numpy()[j]//8*1000+D.col.to_numpy()[j]//8)
    ok=len(j)>=100 and len(b)>=10;global_support[g]={"candidate_cells":len(j),"blocks8":len(b),"admitted":bool(ok)}
    if not ok:k[j]=False
ii=np.flatnonzero(k);d=D.iloc[ii][["parent_id","range_window","row","col"]].rename(columns={"range_window":"region"}).reset_index(drop=True)
arms["global"]=(ii,d,8,False)
# Freeze support and all exact identities before calculating the new regional effects.
plan={"stage":"B58X fixed support","arms":{},"global_support":global_support}
for tag,(ii,d,grain,eq) in arms.items():
    plan["arms"][tag]={"cells":len(ii),"taxa":int(M[ii].any(0).sum()),"regions":d.region.value_counts().to_dict(),"grain":grain,
                      "identity_sha256":sha(d[["parent_id","region"]].to_csv(index=False).encode())}
save(OUT/"support_plan.json",plan);print("B58X_SUPPORT",dump(plan),flush=True)
def region_stats(ii,d,grain,eq,do_null,seed):
    w=ww(d,grain,eq);v=P[ii]
    G=v.T@(w[:,None]*v);np.fill_diagonal(G,0.)
    active=M[ii].any(0);er=expected(active)
    req(np.isclose(G.sum(),w@(1-1/n[ii]),atol=1e-10),"pair weight mass")
    O=np.array([G[k].sum() for k in masks]);q=np.array([[np.sum(G*k*a) for k in masks] for a in dist])
    e0=np.array([[np.sum(G*k*a) for k in masks] for a in E0])
    rr=np.array([[np.sum(G*k*a) for k in masks] for a in er])
    c0=global_d*O[None,:]
    parts=np.stack([c0,e0-c0,rr-e0,q-rr],axis=2)
    close("weighted cell pair Q",q,np.einsum("i,ijk->jk",w,Q[ii]))
    close("weighted opportunity",O,w@op[ii])
    close("four component closure",parts.sum(2),q)
    close("axis decomposition",parts[0],parts[1:].sum(0))
    # Per-cell placement component with region-specific repertoire, preserving original incidence.
    exp_cell=np.column_stack([np.sum((v@(er[0]*mask))*v,axis=1) for mask in masks])
    close("regional expectation cell replay",w@exp_cell,rr[0])
    placement=Q[ii,0,:]-exp_cell
    out={"cells":len(ii),"taxa":int(active.sum()),"genera":len(set(gen[active])),"families":len(set(fam[active])),
         "weighted_coverage":float(w@cov[ii]),"horizontal_Q":float(q[0].sum()),"self_pair_mass":float(w@(1/n[ii])),
         "categories":{}}
    for j,k in enumerate(labels):
        out["categories"][k]={"opportunity":float(O[j]),"Q":float(q[0,j]),"Q_share":ratio(q[0,j],q[0].sum()),
            "conditional_distance":ratio(q[0,j],O[j]),"global_class_distance":float(global_d[0,j]),
            "global_genus_pair_distance":ratio(e0[0,j],O[j]),"regional_genus_pair_distance":ratio(rr[0,j],O[j]),
            "regional_null_Q":float(rr[0,j]),"observed_expected_ratio":ratio(q[0,j],rr[0,j]),
            "components":dict(zip(["opportunity","lineage_pair_composition","regional_repertoire","geographic_arrangement"],parts[0,j].tolist())),
            "axis_Q":{"AR":float(q[1,j]),"WL":float(q[2,j])},
            "axis_components":{name:parts[k0,j].tolist() for k0,name in [(1,"AR"),(2,"WL")]}}
    # Genus-level contributions. The null fixes each regional genus repertoire and all range geometry.
    gs=[];draw=np.zeros(NNULL);informative=[];rng=np.random.default_rng(seed)
    for g in sorted(set(gen[active])):
        a=np.flatnonzero(active&(gen==g));GG=G[np.ix_(a,a)];o=float(GG.sum())
        if len(a)<2 or o<=1e-15:continue
        dd=dist[0][np.ix_(a,a)];ex=float(o*dd.sum()/(len(a)*(len(a)-1)));ob=float(np.sum(GG*dd));delta=ob-ex
        g0=np.flatnonzero(gen==g);glo=float(dist[0][np.ix_(g0,g0)].sum()/(len(g0)*(len(g0)-1)))
        gg={"genus":str(g),"family":str(fam[a[0]]),"active_species":len(a),"global_measured_species":len(g0),
            "opportunity":o,"opportunity_share_WG":ratio(o,O[2]),"Q":ob,"Q_share_WG":ratio(ob,q[0,2]),
            "observed_distance":ob/o,"regional_pool_distance":ex/o,"global_pool_distance":glo,"expected_Q":ex,"arrangement_delta":delta}
        if do_null:
            p=np.stack([rng.permutation(len(a)) for _ in range(NNULL)])
            zdraw=np.einsum("ij,kij->k",GG,dd[p[:,:,None],p[:,None,:]])
            var=float(zdraw.std());draw+=zdraw
            info=len(a)>=3 and var>1e-12
            gg.update(informative=bool(info),null_sd=var,distinct_assignments=len({r.tobytes() for r in p}))
            if info:informative.append(len(a))
        gs.append(gg)
    close("WG genus opportunity",np.array([sum(g["opportunity"] for g in gs)]),np.array([O[2]]))
    close("WG genus Q",np.array([sum(g["Q"] for g in gs)]),np.array([q[0,2]]))
    close("WG genus expected",np.array([sum(g["expected_Q"] for g in gs)]),np.array([rr[0,2]]))
    close("WG genus arrangement",np.array([sum(g["arrangement_delta"] for g in gs)]),np.array([q[0,2]-rr[0,2]]))
    out["WG_concentration"]={"genera_with_pairs":len(gs),
        "max_opportunity_genus":max(gs,key=lambda g:g["opportunity"]) if gs else None,
        "max_Q_genus":max(gs,key=lambda g:g["Q"]) if gs else None,
        "max_abs_arrangement_genus":max(gs,key=lambda g:abs(g["arrangement_delta"])) if gs else None,
        "leave_one_genus_out_arrangement_range":[float(min(q[0,2]-rr[0,2]-g["arrangement_delta"] for g in gs)),float(max(q[0,2]-rr[0,2]-g["arrangement_delta"] for g in gs))] if gs else None}
    if do_null:
        ex=rr[0,2];obs=q[0,2]-ex;dd=draw-ex
        supported=len(informative)>=3 and sum(informative)>=10 and ex>1e-14 and dd.std()>1e-12
        out["WG_null"]={"status":"COMPUTED" if supported else "SUPPORT_STOP","informative_genera":len(informative),"informative_taxa":sum(informative),"draws":NNULL,
            "observed_Q":float(q[0,2]),"exact_expected_Q":float(ex),"observed_delta":float(obs),"null_mean_delta":float(dd.mean()),
            "null_sd":float(dd.std()),"null_interval":np.quantile(dd,[.025,.975]).tolist(),"distinct_rounded_statistics":len(np.unique(dd.round(12))),
            "p_two_sided":float((1+np.sum(abs(dd)>=abs(obs)-1e-12))/(NNULL+1)) if supported else None}
    return out,gs,placement,(draw-rr[0,2]) if do_null else None
def holm(ps,slots):
    order=sorted((1. if ps.get(k) is None else ps[k],k) for k in slots);a={};v=0.
    for j,(p,k) in enumerate(order):
        v=max(v,min(1.,p*(len(slots)-j)));a[k]=None if ps.get(k) is None else v
    return a
result={"stage":"B58X mapped trait FD","height_calibrated":False,"original_H1_H2_supported":False,"support":plan,"source_receipts":receipts,"global_class_distances":dict(zip(axes,global_d.tolist())),"arms":{}}
genusrows=[];cellframes={};summaryrows=[]
for ai,(tag,(ii,d,grain,eq)) in enumerate(arms.items()):
    o={};pp=np.zeros((len(ii),3));outcells=d.copy();do_null=tag in ["primary","global"];fullw=ww(d,grain,eq)
    for gi,g in enumerate(sorted(set(d.region))):
        ix=np.flatnonzero(d.region.to_numpy()==g);q,gs,p,null=region_stats(ii[ix],d.iloc[ix],grain,eq,do_null,[SEED,ai,gi])
        pp[ix]=p;o[g]=q
        for v0 in gs:genusrows.append({"arm":tag,"region":g,**v0})
        if null is not None:pd.DataFrame({"delta":null}).to_csv(OUT/f"{tag}_{g}_WG_null.csv",index=False)
        if tag=="primary":
            close("B58W regional total replay",np.array([q["horizontal_Q"]]),np.array([old["arms"]["primary"]["regions"][g]["horizontal_Q"]]))
    if do_null:
        slots=sorted(set(d.region)) if tag=="primary" else regions
        req(len(slots)==(5 if tag=="primary" else 6),"fixed multiplicity slots")
        adj=holm({g:q["WG_null"]["p_two_sided"] for g,q in o.items()},slots)
        for g,q in o.items():q["WG_null"]["holm_p"]=adj[g]
    oq=np.einsum("i,ij->j",fullw,op[ii]);qq=np.einsum("i,ij->j",fullw,Q[ii,0,:]);pp0=fullw@pp
    summary={"cells":len(ii),"taxa":int(M[ii].any(0).sum()),"regions":len(o),"weighted_coverage":float(fullw@cov[ii]),"Q":float(qq.sum()),
             "categories":{k:{"opportunity":float(oq[j]),"Q":float(qq[j]),"share":ratio(qq[j],qq.sum()),"distance":ratio(qq[j],oq[j]),
                               "arrangement":float(pp0[j]),"regional_expected_Q":float(qq[j]-pp0[j])} for j,k in enumerate(labels)}}
    if tag=="primary":close("B58W total replay",np.array([summary["Q"]]),np.array([old["arms"]["primary"]["summary"]["horizontal_Q"]]))
    result["arms"][tag]={"summary":summary,"regions":o}
    outcells["known_wing"]=n[ii].astype(int);outcells["coverage"]=cov[ii];outcells["weight"]=fullw;outcells["Q"]=Q[ii,0,:].sum(1)
    for j,k in enumerate(labels):
        outcells["O_"+k]=op[ii,j];outcells["Q_"+k]=Q[ii,0,j]
        outcells["D_"+k]=np.divide(Q[ii,0,j],op[ii,j],out=np.full(len(ii),np.nan),where=op[ii,j]>0)
        outcells["Q_share_"+k]=Q[ii,0,j]/outcells.Q
        outcells["arrangement_"+k]=pp[:,j]
    outcells.to_csv(OUT/(tag+"_cell_pair_FD.csv.gz"),index=False,compression={"method":"gzip","mtime":0})
    cellframes[tag]=outcells
    for g,q in o.items():
        for k,v0 in q["categories"].items():
            summaryrows.append({"arm":tag,"region":g,"category":k,"cells":q["cells"],"taxa":q["taxa"],"O":v0["opportunity"],
                                "Q":v0["Q"],"share":v0["Q_share"],"D":v0["conditional_distance"],"expected_D":v0["regional_genus_pair_distance"],**v0["components"]})
    print("B58X_ARM",tag,dump(summary),flush=True)
    for g,q in o.items():
        print("B58X_REGION",tag,g,dump({k:v for k,v in q.items() if k not in ["WG_concentration"]}),flush=True)
    save(OUT/"result.json",result)
pd.DataFrame(genusrows).to_csv(OUT/"genus_opportunity_repertoire_arrangement.csv",index=False)
pd.DataFrame(summaryrows).to_csv(OUT/"regional_pair_FD_decomposition.csv",index=False)
# Aggregate maps only; no raw species range redistribution.
cols=["Q","O_WG","D_WG","Q_share_WG","Q_WG","arrangement_WG"]
rasters={}
for tag in ["primary","global"]:
    d=cellframes[tag];g=np.full((len(cols),51120),-9999.,np.float32)
    for j,c in enumerate(cols):
        a=d[c].to_numpy(float);ok=np.isfinite(a);g[j,d.parent_id.to_numpy(int)[ok]]=a[ok].astype(np.float32)
    g=g.reshape((len(cols),)+shape);p=OUT/(tag+"_observed_trait_FD.tif")
    with rasterio.open(p,"w",driver="GTiff",width=360,height=142,count=len(cols),dtype="float32",crs="EPSG:6933",transform=Affine(*tr),nodata=-9999.,compress="deflate") as f:
        f.write(g);f.update_tags(scope="mapped known species, no observed local coexistence or height",stage="B58X")
        for j,c in enumerate(cols,1):f.set_band_description(j,c)
    with rasterio.open(p) as f:req(np.array_equal(f.read(),g) and f.crs.to_epsg()==6933 and f.descriptions==tuple(cols),"readback "+tag)
    rasters[tag]={"sha256":sha(p.read_bytes()),"bands":cols,"valid_pixels":(g!=-9999).sum((1,2)).tolist()}
    if tag=="global":
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(2,2,figsize=(13,7.5),constrained_layout=True)
        for a,j,t in zip(ax.flat,[0,1,2,3],["Mapped wing trait FD (Rao Q)","Congeneric pair opportunity","Conditional within-genus trait disparity","Within-genus share of total FD"]):
            z0=np.where(g[j]==-9999,np.nan,g[j]);im=a.imshow(z0,interpolation="nearest");a.set_title(t,fontsize=10);a.set_xticks([]);a.set_yticks([]);fig.colorbar(im,ax=a,shrink=.7)
        fig.suptitle("B58X | Source-known traits and range overlap, not actual coexistence or height")
        fig.savefig(OUT/"global_pair_FD_overview.png",dpi=180);plt.close(fig)
result["rasters"]=rasters;result["audit"]=audit;result["direct_pair_checks"]=checks
save(OUT/"result.json",result)
print("B58X_AUDIT",dump(audit),flush=True);print("B58X_DONE",flush=True)
