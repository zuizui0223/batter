"""New own-macro mapped structural exposure breadth. Pinned environment replay; no field-paper reanalysis."""
import os,sys,json,hashlib,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

PRIOR=Path("prior/prospective/macro_community_fd").resolve()
sys.path.insert(0,str(PRIOR))
import macro_fd_v55b_regional_exposure_prediction as prior
OUT=Path("macro_breadth_output");OUT.mkdir(exist_ok=True)
R={"status":"START","prior_commit":"fe9f59cdbe1a0fd8cce58bab20e9916d56f00863","design":"8dec3da8e10dd4b3267c48fdac801038d2a1d6f1","limits":["Mapped potential forest exposure; not used flight volume or occupancy.","Matching broad tiles does not preserve exact contiguous polygon geometry.","Mean forest structure at 12 km is not 3D free-path connectivity."]}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
    print("BREADTH_STAGE="+R["status"],flush=True)
def need(x,msg):
    if not x:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def groups(rc,g):
    return np.unique(rc//g,axis=0,return_inverse=True)
def region_residuals(vals,rc,rid,regions):
    residual=np.full((len(vals),2),np.nan);out={}
    for i,reg in enumerate(regions):
        ix=np.flatnonzero(rid==i);keys,inv=groups(rc[ix],40);inv=inv.ravel()
        order=sorted(range(len(keys)),key=lambda b:sha(str(tuple(keys[b])).encode()))
        f=np.empty(len(keys),int);f[order]=np.arange(len(keys))%5
        fold=f[inv]
        # Projected native grid coordinates in thousands of cells, their quadratic terms.
        xy=rc[ix].astype(float)/1000
        X=np.c_[vals[ix,2:],xy,xy**2];Y=vals[ix,:2]
        pred=np.full_like(Y,np.nan);ss=[]
        for k in range(5):
            tr=fold!=k;te=~tr
            need(te.any() and tr.any() and not(set(inv[tr])&set(inv[te])),"environment fold")
            n=np.bincount(inv[tr],minlength=len(keys))
            w=1/n[inv[tr]];w/=w.sum()
            mu=w@X[tr];sd=np.sqrt(w@((X[tr]-mu)**2));active=sd>1e-12;sd[~active]=1
            a=(X[tr]-mu)/sd;b=(X[te]-mu)/sd;a[:,~active]=0;b[:,~active]=0
            ym=w@Y[tr];beta=np.linalg.solve(a.T@(w[:,None]*a)+.1*np.eye(a.shape[1]),a.T@(w[:,None]*(Y[tr]-ym)))
            pred[te]=ym+b@beta
            ss.append({"fold":k,"test_cells":int(te.sum()),"test_blocks":int(len(set(inv[te])))})
        E=Y-pred;need(np.isfinite(E).all(),"nonfinite environment residual")
        residual[ix]=E
        out[str(reg)]={"cells":len(ix),"blocks":len(keys),"r2_descriptive":(1-(E**2).mean(0)/Y.var(0)).tolist(),"folds":ss}
    return residual,out
def tile_stats(y, inv, sel, valid, bins):
    def moments(mask):
        n=np.bincount(inv[mask],minlength=bins)
        su=np.column_stack([np.bincount(inv[mask],weights=y[mask,j],minlength=bins) for j in range(2)])
        ss=np.column_stack([np.bincount(inv[mask],weights=y[mask,j]**2,minlength=bins) for j in range(2)])
        mu=su/np.maximum(n[:,None],1)
        v=np.maximum(0,ss-su*mu)/np.maximum(n[:,None]-1,1)
        return n,mu,v
    n,mu,v=moments(sel);N,ref,rv=moments(valid)
    good=(n>=5)&(N-n>=5)
    return good,n,N,mu,ref,v,rv
def calc(df, M, names, row,col,rid,regions, values, grain, block_equal=True):
    rc=np.c_[row,col];ni={str(v):i for i,v in enumerate(names)}
    records=[];support={}
    for i,r in enumerate(regions):
        ix=np.flatnonzero(rid==i);keys,inv=groups(rc[ix],grain);inv=inv.ravel()
        y=values[ix];floor=np.maximum(y.var(0),1e-12)*1e-12
        for d in df[df.region==r].to_dict("records"):
            m=M[ni[d["species"]],ix];sel=m==1;valid=m!=0
            good,n,N,mu,ref,v,rv=tile_stats(y,inv,sel,valid,len(keys))
            k=int(good.sum());cnt=int(n[good].sum())
            rec={**d,"tiles":k,"mixed_inside":cnt,"mixed_fraction":float(cnt/max(1,int(sel.sum()))),"inside_cells_replay":int(sel.sum())}
            if k>=5:
                w=np.ones(k)/k if block_equal else n[good]/n[good].sum()
                vv=w@v[good];bb=w@rv[good]
                ratio=np.log((vv+floor)/(bb+floor));delta=w@(mu[good]-ref[good])
                rec.update(log_breadth_height=float(ratio[0]),log_breadth_pavd=float(ratio[1]),mean_resid_height=float(delta[0]),mean_resid_pavd=float(delta[1]),inside_var_height=float(vv[0]),inside_var_pavd=float(vv[1]),pool_var_height=float(bb[0]),pool_var_pavd=float(bb[1]))
            records.append(rec)
    dd=pd.DataFrame(records)
    good=dd.tiles>=5
    for r in regions:
        x=dd[(dd.region==r)&good]
        support[str(r)]={"species":int(x.species.nunique()),"genera":int(x.genus.nunique()),"median_mixed_tiles":float(x.tiles.median()) if len(x) else None,"rows":len(x)}
    admit=[r for r,z in support.items() if z["species"]>=10 and z["genera"]>=5]
    return dd[good&dd.region.isin(admit)].reset_index(drop=True),support,dd[["species","region","tiles","mixed_inside","mixed_fraction","inside_cells_replay"]],admit
YCOL=["log_breadth_height","log_breadth_pavd"]
BASE=["log_BM","log_global_range_area_km2","in_range_fraction","tiles","mixed_fraction","mean_resid_height","mean_resid_pavd","delta_bio1","delta_bio4","delta_bio5","delta_bio6","delta_bio12","delta_bio15","delta_cover","delta_log1p_PAI","delta_abs_lat"]
W=["log_AR","log_WL"];A=["log_PF","log_duration","log_band"]
MODELS=["N","B","W","A","WA"]
def weights(d):
    ng=d.groupby("region").genus.transform("nunique").to_numpy()
    ns=d.groupby(["region","genus"]).species.transform("size").to_numpy()
    w=1/(d.region.nunique()*ng*ns)
    need(abs(w.sum()-1)<1e-10,"weight sum")
    return w
def kernel(X,tr,te,w):
    x=X[tr];b=X[te];mu=w@x;sd=np.sqrt(w@((x-mu)**2));active=sd>1e-12;sd[~active]=1
    x=(x-mu)/sd;b=(b-mu)/sd;x[:,~active]=0;b[:,~active]=0
    return x@x.T/X.shape[1],b@x.T/X.shape[1]
def score(d,phy,names,kind):
    reg=d.region.to_numpy();gen=d.genus.to_numpy();Y=d[YCOL].to_numpy()
    ix={s:i for i,s in enumerate(names)};sp=np.array([ix[s] for s in d.species]);P=phy[np.ix_(sp,sp)]
    X={k:d[v].to_numpy(float) for k,v in [("B",BASE),("W",W),("A",A)]}
    pred=np.full((len(d),5,2),np.nan);sc=np.full((len(d),2),np.nan)
    folds=[(r,g) for r,g in sorted(set(zip(reg,gen)))] if kind=="double" else [(None,g) for g in sorted(set(gen))]
    for r,g in folds:
        tr=gen!=g;te=gen==g
        if r is not None:tr&=reg!=r;te&=reg==r
        tr=np.flatnonzero(tr);te=np.flatnonzero(te)
        need(len(tr)>=30 and len(te)>0,"trait fold support")
        need(not set(gen[tr])&set(gen[te]),"genus leakage")
        if r is not None:need(not set(reg[tr])&set(reg[te]),"region leakage")
        w=weights(d.iloc[tr]);y=Y[tr];mu=w@y;v=w@((y-mu)**2);need(np.all(v>1e-12),"degenerate response")
        sc[te]=v;pred[te,0]=mu
        kb,kt=kernel(X["B"],tr,te,w);kb+=P[np.ix_(tr,tr)];kt+=P[np.ix_(te,tr)]
        kw,kwt=kernel(X["W"],tr,te,w);ka,kat=kernel(X["A"],tr,te,w)
        h=np.ones((len(tr),1));ht=np.ones((len(te),1))
        for j,(K,Kt) in enumerate([(kb,kt),(kb+kw,kt+kwt),(kb+ka,kt+kat),(kb+kw+ka,kt+kwt+kat)],1):
            pred[te,j]=prior.v50.krr(K,Kt,h,ht,y,w,verify=j==1)
    need(np.isfinite(pred).all() and np.isfinite(sc).all(),"prediction missing")
    loss=(pred-Y[:,None,:])**2/sc[:,None,:]
    # Equal region / genus / species; preserve genus identities in bootstrap.
    regions=sorted(set(reg));gs=sorted(set(gen));mat=np.zeros((len(regions),len(gs),5,2));present=np.zeros(mat.shape[:2],bool)
    for i,r in enumerate(regions):
        for j,g in enumerate(gs):
            q=(reg==r)&(gen==g)
            if q.any():mat[i,j]=loss[q].mean(0);present[i,j]=True
    rmean=mat.sum(1)/present.sum(1)[:,None,None];m=rmean.mean(0)
    need(np.allclose(m,np.einsum("i,ijk->jk",weights(d),loss)),"score weighting")
    def gains(a):
        a=np.concatenate([a,a.mean(-1,keepdims=True)],axis=-1)
        return {new+"_vs_"+old:100*(1-a[...,MODELS.index(new),:]/a[...,MODELS.index(old),:]) for new,old in [("B","N"),("W","B"),("A","B"),("WA","B"),("WA","W"),("WA","A")]}
    rng=np.random.default_rng(20261202);draw=rng.multinomial(len(gs),np.full(len(gs),1/len(gs)),size=9999)
    den=draw@present.T.astype(int);ok=(den>0).all(1)
    boot=np.zeros((ok.sum(),5,2))
    for i in range(len(regions)):
        boot+=(draw[ok]@mat[i].reshape(len(gs),-1)).reshape(-1,5,2)/den[ok,i,None,None]/len(regions)
    q=d[["species","region","genus"]+YCOL].copy()
    for j,k in enumerate(MODELS):
        for l,y in enumerate(YCOL):q[k+"_"+y]=pred[:,j,l]
    return {"folds":len(folds),"standardized_mse":dict(zip(MODELS,m.tolist())),"gain_percent":{k:v.tolist() for k,v in gains(m).items()},"regional_gain_percent":{r:{k:v.tolist() for k,v in gains(rmean[i]).items()} for i,r in enumerate(regions)},"conditional_genus_bootstrap_95":{k:np.quantile(v,[.025,.975],axis=0).tolist() for k,v in gains(boot).items()},"valid_bootstrap":int(ok.sum())},q
def summarize(d):
    out={}
    for r,x in d.groupby("region"):
        # Equal genus first; species-region counts not independent.
        a=x.groupby("genus")[YCOL].mean()
        out[r]={"rows":len(x),"species":int(x.species.nunique()),"genera":len(a),"geomean_ratio":np.exp(a.mean()).tolist(),"median_species_ratio":np.exp(x[YCOL].median()).tolist(),"fraction_species_below1":(x[YCOL]<0).mean().tolist()}
    g=d.groupby(["region","genus"])[YCOL].mean().groupby("region").mean()
    return {"regions":out,"region_genus_equal_geomean_ratio":np.exp(g.mean()).tolist()}
def selftest():
    y=np.array([[1.,2.],[2.,4.],[3.,6.],[4.,8.],[5.,10.],[6.,12.],[7.,14.],[8.,16.],[9.,18.],[10.,20.]])
    s=np.arange(10)<5
    a,n,N,m,r,v,rv=tile_stats(y,np.zeros(10,int),s,np.ones(10,bool),1)
    need(a.tolist()==[True] and np.allclose(v[0],y[:5].var(0,ddof=1)) and np.allclose(rv[0],y.var(0,ddof=1)),"variance selftest")
def main():
    selftest();o={}
    R["status"]="PINNED_SUPPORT";save()
    names,m24,m12,areas,row,col,rid,regions,fam,excluded,keys=prior.acquire_support(o)
    prior.fetch_artifact(15438654466,"f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b",2*1024**2,"v55_old_predictions.zip")
    with zipfile.ZipFile("v55_old_predictions.zip") as z:
        need(z.testzip() is None,"archive CRC")
        b=z.read("macro_fd_v55b_predictions.csv");need(sha(b)=="f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf","predictions hash")
        import io
        d=pd.read_csv(io.BytesIO(b));d=d[(d.design=="primary24")&(d.cohort=="full")].copy()
        c=z.read("macro_fd_v55b_phylo.npz");need(sha(c)=="d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69","phylo hash")
        with np.load(io.BytesIO(c),allow_pickle=False) as a:
            need(np.array_equal(a["names"],names),"phylo order");phy=a["cov"].copy()
    need(len(d)==145 and d.species.nunique()==122,"original row roster")
    need(set(zip(d.region,d.species))==set(map(tuple,keys)),"exact support replay")
    R["support_replay"]=o["support"];R["status"]="ENVIRONMENT_REPLAY";save()
    vals=prior.acquire_environment(o,row,col,rid,regions)
    ni={str(v):i for i,v in enumerate(names)};ri={str(v):i for i,v in enumerate(regions)}
    err=0.
    for x in d.itertuples():
        ix=(rid==ri[x.region])&(m24[ni[x.species]]==1)
        need(ix.sum()==x.inside_cells,"inside cell count")
        e=np.max(np.abs(vals[ix,:2].mean(0)-[x.raw_focal_log1p_RH98,x.raw_focal_bottom_half_PAVD]));err=max(err,float(e))
    need(err<1e-9,"focal mean replay")
    R["replay_max_mean_error"]=err;R["environment"]=o["environment"]
    R["status"]="ENVIRONMENT_RESIDUALS";save()
    residual,diagnostic=region_residuals(vals,np.c_[row,col],rid,regions)
    R["environment_residuals"]=diagnostic
    R["analyses"]={};allpred=[];allrows=[];allsupport=[]
    for tag,M,V,g,equal in [
        ("primary24_192km",m24,residual,16,True),
        ("raw24_192km",m24,vals[:,:2],16,True),
        ("guard12_192km",m12,residual,16,True),
        ("count_weight24_192km",m24,residual,16,False),
        ("guard24_96km",m24,residual,8,True),
        ("guard24_480km",m24,residual,40,True)]:
        R["status"]="SCORING_"+tag;save()
        a,support,census,regs=calc(d,M,names,row,col,rid,regions,V,g,equal)
        census["design"]=tag;allsupport.append(census)
        pd.concat(allsupport,ignore_index=True).to_csv(OUT/"support.csv",index=False)
        rec={"support":support,"admitted_regions":regs,"rows":len(a),"species":int(a.species.nunique()),"genera":int(a.genus.nunique())}
        R["analyses"][tag]=rec
        if len(regs)<4:rec["status"]="SUPPORT_STOP";save();continue
        rec["status"]="SCORED";rec["breadth"]=summarize(a)
        a["analysis"]=tag
        use=["analysis","species","region","genus","family","tiles","mixed_inside","mixed_fraction"]+YCOL+["mean_resid_height","mean_resid_pavd","inside_var_height","inside_var_pavd","pool_var_height","pool_var_pavd"]
        allrows.append(a[use]);pd.concat(allrows,ignore_index=True).to_csv(OUT/"breadth.csv",index=False)
        for kind in ["double","genus"]:
            x,p=score(a,phy,names,kind);rec[kind]=x;p["analysis"]=tag;p["holdout"]=kind;allpred.append(p)
            pd.concat(allpred,ignore_index=True).to_csv(OUT/"predictions.csv",index=False);save()
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R["last_status"]=R["status"];R["status"]="STOP";R["error_type"]=type(e).__name__
        if isinstance(e,(ValueError,AssertionError)):R["validation"]=str(e)[:180]
        save();raise
