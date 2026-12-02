"""V2 matched projected displacement on the own native forest grid."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import run as v1

OUT=Path("macro_displacement_output");OUT.mkdir(exist_ok=True)
R={"status":"START","design":"3cbd4b4cb4782a9064749d0ad9b01c7a793a6c7f","scope":"mapped structural dissimilarity at matched projected displacement","limits":["Range maps, not realized occupancy.","Projected offsets, not exact geodesic distances.","Pair midpoint, boundary geometry and fine-scale environment may still differ.","Pairs share cells and species; no independent pair inference."]}
OFFSET=[(dr,dc) for k in (1,2,4,8) for dr,dc in ((0,k),(k,0),(k,k),(k,-k))]
EDGES=np.array([.25,.5,1.])
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("DISPLACEMENT_STAGE",R["status"],flush=True)
def need(x,msg):
    if not x:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def readzip(name,artifact,expected,cap=4*1024**2):
    v1.prior.fetch_artifact(artifact,expected,cap,name)
    z=zipfile.ZipFile(name);need(z.testzip() is None,"archive CRC")
    return z
def pair_arrays(rc,shape):
    keys,tile=v1.groups(rc,16);tile=tile.ravel()
    grid=np.full(shape,-1,np.int32);grid[tuple(rc.T)]=np.arange(len(rc))
    aa=[];bb=[];ss=[]
    for k,(dr,dc) in enumerate(OFFSET):
        y=rc[:,0]+dr;x=rc[:,1]+dc
        a=np.flatnonzero((y>=0)&(y<shape[0])&(x>=0)&(x<shape[1]))
        b=grid[y[a],x[a]]
        q=b>=0;a=a[q];b=b[q]
        q=tile[a]==tile[b];a=a[q];b=b[q]
        need(np.all(rc[b]-rc[a]==np.array([dr,dc])),"offset mismatch")
        aa.append(a);bb.append(b);ss.append(tile[a]*len(OFFSET)+k)
    a,b,s=map(np.concatenate,(aa,bb,ss))
    return a,b,s,len(keys)
def mean_by(s,v,mask,nb):
    n=np.bincount(s[mask],minlength=nb)
    x=np.column_stack([np.bincount(s[mask],weights=v[mask,j],minlength=nb) for j in range(v.shape[1])])
    return n,x/np.maximum(n[:,None],1)
def tilemean(z,tile,n,weights=None):
    w=np.ones(len(z)) if weights is None else weights
    den=np.bincount(tile,weights=w,minlength=n);q=den>0
    num=np.column_stack([np.bincount(tile,weights=w*z[:,j],minlength=n) for j in range(z.shape[1])])
    return (num[q]/den[q,None]).mean(0)
def one_species(m,a,b,s,features,nt,nbin,floor,reference):
    ii=(m[a]==1)&(m[b]==1);vv=(m[a]!=0)&(m[b]!=0);oo=(m[a]==-1)&(m[b]==-1)
    nb=nt*len(OFFSET)*nbin
    n,inc=mean_by(s,features,ii,nb);N,ref=mean_by(s,features,vv if reference=="pool" else oo,nb)
    good=(n>=5)&((N-n>=5) if reference=="pool" else (N>=5))
    idx=np.flatnonzero(good);tiles=idx//(len(OFFSET)*nbin)
    count=len(np.unique(tiles));rec={"tiles":count,"strata":len(idx),"inside_pairs":int(n[good].sum()),"reference_pairs":int(N[good].sum()),"all_inside_pairs":int(ii.sum())}
    rec["mixed_fraction"]=rec["inside_pairs"]/max(1,rec["all_inside_pairs"])
    if count<5:return rec
    x=tilemean(inc[good],tiles,nt);z=tilemean(ref[good],tiles,nt)
    # Both projected displacement squared (last column) means must agree.
    err=abs(x[3]-z[3]);need(err<1e-9,"matched geometry equality")
    w=tilemean(inc[good],tiles,nt,N[good]);wr=tilemean(ref[good],tiles,nt,N[good])
    # Diagnostic without matching stratum weights (different inside/reference weights).
    ui=tilemean(inc[good],tiles,nt,n[good]);ur=tilemean(ref[good],tiles,nt,N[good])
    ratio=np.log((x[:2]+floor)/(z[:2]+floor))
    rec.update(log_breadth_height=float(ratio[0]),log_breadth_pavd=float(ratio[1]),
       inside_msd_height=float(x[0]),inside_msd_pavd=float(x[1]),ref_msd_height=float(z[0]),ref_msd_pavd=float(z[1]),
       environmental_contrast_ratio=float((x[2]+1e-12)/(z[2]+1e-12)),
       geometry_ratio=float(x[3]/z[3]),geometry_error=float(err),
       ref_count_matched_height=float(np.log((w[0]+floor[0])/(wr[0]+floor[0]))),
       ref_count_matched_pavd=float(np.log((w[1]+floor[1])/(wr[1]+floor[1]))),
       unmatched_height=float(np.log((ui[0]+floor[0])/(ur[0]+floor[0]))),
       unmatched_pavd=float(np.log((ui[1]+floor[1])/(ur[1]+floor[1]))))
    return rec
def summarize(d,cols=v1.YCOL,bootstrap=True):
    g=d.groupby(["region","genus"])[list(cols)].mean()
    rg=g.groupby("region").mean()
    rr={"ratio":np.exp(rg.mean()).tolist(),"regions":{str(r):np.exp(x).tolist() for r,x in rg.iterrows()},"fraction_rows_below1":(d[list(cols)]<0).mean().tolist(),"leave_one_region_ratio":{str(r):np.exp(rg.drop(r).mean()).tolist() for r in rg.index}}
    if bootstrap:
        gs=sorted(d.genus.unique());regs=sorted(d.region.unique())
        arr=np.zeros((len(regs),len(gs),len(cols)));present=np.zeros(arr.shape[:2],bool)
        for i,r in enumerate(regs):
            for j,s in enumerate(gs):
                if (r,s) in g.index:arr[i,j]=g.loc[r,s];present[i,j]=True
        rng=np.random.default_rng(20261202);draw=rng.multinomial(len(gs),np.ones(len(gs))/len(gs),9999)
        den=draw@present.T.astype(int);ok=(den>0).all(1)
        boot=np.mean([draw[ok]@arr[i]/den[ok,i,None] for i in range(len(regs))],axis=0)
        rr["conditional_genus_bootstrap_95"]=np.exp(np.quantile(boot,[.025,.975],axis=0)).tolist()
        rr["valid_bootstrap"]=int(ok.sum())
    return rr
def selftest():
    rc=np.array([[0,0],[0,1],[1,0],[1,1],[0,16],[0,17]])
    a,b,s,t=pair_arrays(rc,(32,32))
    need(len(a)==7 and len(set(zip(a,b)))==7,"pair enumeration toy")
    # Complete local comparison; same distance, different residual increments.
    a=np.arange(10)*2;b=a+1;s=np.zeros(10,dtype=int)
    m=np.repeat(np.r_[np.ones(5),-np.ones(5)],2)
    f=np.column_stack([np.r_[np.ones(5),np.full(5,4.)],np.ones(10),np.ones(10),np.ones(10)])
    n,x=mean_by(s,f,m[a]==1,1);N,z=mean_by(s,f,m[a]!=0,1)
    need(n[0]==5 and N[0]==10 and x[0,0]==1 and z[0,0]==2.5,"matched toy")
def main():
    selftest();o={}
    R["status"]="PINNED_SUPPORT";save()
    names,m24,m12,areas,row,col,rid,regions,fam,excluded,keys=v1.prior.acquire_support(o)
    with readzip("old_predictions.zip",15438654466,"f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b") as z:
        b=z.read("macro_fd_v55b_predictions.csv");need(sha(b)=="f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf","predictions hash")
        all_d=pd.read_csv(io.BytesIO(b));all_d=all_d[(all_d.design=="primary24")&(all_d.cohort=="full")].copy()
        b=z.read("macro_fd_v55b_phylo.npz");need(sha(b)=="d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69","phylo hash")
        with np.load(io.BytesIO(b),allow_pickle=False) as q:need(np.array_equal(q["names"],names),"phylo order");phy=q["cov"].copy()
    need(len(all_d)==145 and set(zip(all_d.region,all_d.species))==set(map(tuple,keys)),"prior roster")
    with readzip("breadth_v1.zip",15569358921,"44c0e666b6afc49fe484b673580f90dca700202f318bea804a181a189ca9e0e2") as z:
        b=z.read("breadth.csv");need(sha(b)=="975f30a4d6004ab2806829d11a8654b1a0a3644f37d8b954b649f3d12cfbf0ea","breadth hash")
        d0=pd.read_csv(io.BytesIO(b));d0=d0[d0.analysis=="primary24_192km"]
        need(len(d0)==109 and d0.species.nunique()==96,"V1 cohort")
    d=all_d.merge(d0[["species","region","mean_resid_height","mean_resid_pavd"]],on=["species","region"],how="inner",validate="one_to_one")
    need(len(d)==109,"V1 join")
    R["status"]="ENVIRONMENT_REPLAY";save()
    vals=v1.prior.acquire_environment(o,row,col,rid,regions)
    ni={str(s):i for i,s in enumerate(names)};ri={str(r):i for i,r in enumerate(regions)}
    err=0.
    for x in all_d.itertuples():
        ix=(rid==ri[x.region])&(m24[ni[x.species]]==1)
        need(ix.sum()==x.inside_cells,"inside count replay")
        err=max(err,float(np.abs(vals[ix,:2].mean(0)-[x.raw_focal_log1p_RH98,x.raw_focal_bottom_half_PAVD]).max()))
    need(err<1e-9,"mean replay")
    E,diag=v1.region_residuals(vals,np.c_[row,col],rid,regions)
    R.update(replay_max_mean_error=err,environment=o["environment"],environment_residuals=diag)
    # Keep reusable exact grid, no credentials or observation locations.
    np.savez_compressed("native_environment_cache.npz",row=row,col=col,region=rid,regions=regions,values=vals,residuals=E)
    R["native_environment_cache_sha256"]=sha(Path("native_environment_cache.npz").read_bytes())
    R["status"]="MATCHED_PAIRS";save()
    specs=[("primary",m24,E,True,"pool"),("displacement_only",m24,E,False,"pool"),("outside_only",m24,E,True,"outside"),("raw",m24,vals[:,:2],True,"pool"),("guard12",m12,E,True,"pool")]
    records={k:[] for k,*_ in specs};pair_support={}
    for j,r in enumerate(regions):
        dd=d[d.region==r]
        if not len(dd):continue
        ix=np.flatnonzero(rid==j);rc=np.c_[row[ix],col[ix]]
        a,b,s,nt=pair_arrays(rc,(965,2881))
        # Six climate axes, cover, logPAI. No latitude or outcome in bins.
        U=vals[ix,2:10];sd=U.std(0);sd[sd<1e-12]=1
        contrast=np.sqrt(np.mean(((U[a]-U[b])/sd)**2,axis=1))
        bin_=np.searchsorted(EDGES,contrast,side="right")
        dist=((rc[a]-rc[b])**2).sum(1).astype(float)
        need(np.isfinite(contrast).all(),"environment contrast")
        features={key:np.c_[(V[ix[a]]-V[ix[b]])**2,contrast,dist] for key,V in [("resid",E),("raw",vals[:,:2])]}
        pair_support[str(r)]={"all_cell_pairs":len(a),"tiles":nt,"candidate_rows":len(dd)}
        for tag,M,V,binned,ref in specs:
            ss=s*4+bin_ if binned else s;nbin=4 if binned else 1
            f=features["raw" if tag=="raw" else "resid"]
            floor=np.maximum(V[ix].var(0),1e-12)*1e-12
            for x in dd.to_dict("records"):
                rec=one_species(M[ni[x["species"]],ix],a,b,ss,f,nt,nbin,floor,ref)
                records[tag].append({**x,**rec,"analysis":tag})
        print("REGION_DONE",r,len(a),flush=True)
    R["pair_support"]=pair_support
    R["analyses"]={};admitted={};outrows=[];supports=[]
    for tag,rr in records.items():
        x=pd.DataFrame(rr)
        support={str(r):{"rows":len(q),"species":q.species.nunique(),"genera":q.genus.nunique()} for r in regions for q in [x[(x.region==r)&(x.tiles>=5)]]}
        regs=[r for r,t in support.items() if t["species"]>=10 and t["genera"]>=5]
        xx=x[(x.tiles>=5)&x.region.isin(regs)].copy()
        rec={"status":"SCORED" if len(regs)>=4 else "SUPPORT_STOP","support":support,"regions":regs,"rows":len(xx),"species":xx.species.nunique(),"genera":xx.genus.nunique(),"families":xx.family.nunique()}
        R["analyses"][tag]=rec
        supports.append(x[["analysis","species","region","genus","tiles","strata","inside_pairs","reference_pairs","all_inside_pairs","mixed_fraction"]])
        if len(regs)<4:continue
        rec.update(matched=summarize(xx),unmatched_on_same_strata=summarize(xx,["unmatched_height","unmatched_pavd"],False),reference_count_weighted_matched=summarize(xx,["ref_count_matched_height","ref_count_matched_pavd"],False),geometry_max_error=float(xx.geometry_error.max()),environment_contrast_mean=float(v1.weights(xx)@xx.environmental_contrast_ratio),total_inside_pairs=int(xx.inside_pairs.sum()),total_strata=int(xx.strata.sum()),total_tiles=int(xx.tiles.sum()))
        admitted[tag]=xx
        use=["analysis","species","region","genus","family","tiles","strata","inside_pairs","reference_pairs","all_inside_pairs","mixed_fraction"]+v1.YCOL+["inside_msd_height","inside_msd_pavd","ref_msd_height","ref_msd_pavd","environmental_contrast_ratio","geometry_ratio","geometry_error","ref_count_matched_height","ref_count_matched_pavd","unmatched_height","unmatched_pavd"]
        outrows.append(xx[use])
    pd.concat(supports,ignore_index=True).to_csv(OUT/"support.csv",index=False)
    if outrows:pd.concat(outrows,ignore_index=True).to_csv(OUT/"matched.csv",index=False)
    # Compare primary and sensitivities on exact intersection, without selecting by sign.
    R["intersection"]={}
    if "primary" in admitted:
        p=admitted["primary"];pk=set(zip(p.species,p.region))
        for tag,x in admitted.items():
            if tag=="primary":continue
            k=pk&set(zip(x.species,x.region))
            q=p[[i in k for i in zip(p.species,p.region)]];z=x[[i in k for i in zip(x.species,x.region)]]
            R["intersection"][tag]={"rows":len(k),"regions":sorted(q.region.unique()),"primary":summarize(q,bootstrap=False),"sensitivity":summarize(z,bootstrap=False)}
        R["status"]="TRAIT_PREDICTION";save()
        # Same V1 model; tiles and pair fraction now denote displacement support.
        preds=[]
        for kind in ["double","genus"]:
            sc,pp=v1.score(p.reset_index(drop=True),phy,names,kind);R["analyses"]["primary"][kind]=sc;pp["holdout"]=kind;preds.append(pp)
        pd.concat(preds,ignore_index=True).to_csv(OUT/"predictions.csv",index=False)
    R["status"]="COMPLETE" if "primary" in admitted else "PRIMARY_SUPPORT_STOP";save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R.update(last_status=R["status"],status="STOP",error_type=type(e).__name__)
        if isinstance(e,(ValueError,AssertionError)):R["validation"]=str(e)[:200]
        save();raise
