"""V74 exact-displacement, outside-footprint terrain-only reference; frozen protocol."""
import hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v69_cell_marginal_context_exposure as v
OUT=Path("v74_terrain_matched");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"1eab2fbfcb1fc31f37ce2fe7817958732561ac12"}
def ck(a,m):
    if not a:raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+"\n")
    print("V74_STAGE",R["status"],flush=True)
def read(z,n,h):
    b=z.read(n);ck(sha(b)==h,"member hash "+n);return pd.read_csv(io.BytesIO(b))
def weights(d):
    w=np.ones(len(d));parent=[]
    for k in ["region","family","genus"]:
        w/=d.groupby(parent,sort=False)[k].transform("nunique").to_numpy() if parent else d[k].nunique()
        parent.append(k)
    w/=d.groupby(parent,sort=False).region.transform("size").to_numpy()
    ck(abs(w.sum()-1)<1e-10,"taxonomy weight");return w
def build_geometry(rc):
    h=rc[None,:,:]-rc[:,None,:];u,key,count=np.unique(h.reshape(-1,2),axis=0,return_inverse=True,return_counts=True)
    order=np.argsort(key,kind="stable");lim=np.r_[0,np.cumsum(count)]
    return key.reshape(len(rc),len(rc)),order,lim
def eligible_donors(a,b,ixmask,Z,blocks,i,j):
    keep=~ixmask[a]&~ixmask[b];a,b=a[keep],b[keep]
    if not len(a):return a,b,np.zeros(0,bool),np.zeros(0),np.zeros(0)
    delta=np.c_[Z[a]-Z[i],Z[b]-Z[j]]
    rms=np.sqrt(np.mean(delta**2,axis=1));mx=np.max(abs(delta),axis=1)
    good=(rms<=.75+1e-12)&(mx<=2.5+1e-12)
    if good.sum()<5 or len(np.unique(blocks[a[good]]))<2 or len(np.unique(blocks[b[good]]))<2:good[:]=False
    return a,b,good,rms,mx
def test():
    rc=np.array([(i,j) for i in range(12) for j in range(3)]);n=len(rc);Z=np.c_[rc[:,0]*.04,rc[:,1]*.05];ix=np.array([0,1,3]);m=np.zeros(n,bool);m[ix]=True
    key,order,lim=build_geometry(rc);blocks=rc[:,0]//5*100+rc[:,1]//5
    for i in ix:
        for j in ix:
            k=key[i,j];pair=order[lim[k]:lim[k+1]];a,b,g,_,_=eligible_donors(pair//n,pair%n,m,Z,blocks,i,j)
            literal=[(x,y) for x in range(n) for y in range(n) if not m[x] and not m[y] and np.array_equal(rc[y]-rc[x],rc[j]-rc[i])]
            ck(set(zip(a,b))==set(literal),"toy donor enumeration")
            t=[(x,y) for x,y in literal if np.sqrt(np.mean(np.r_[Z[x]-Z[i],Z[y]-Z[j]]**2))<=.75 and np.max(abs(np.r_[Z[x]-Z[i],Z[y]-Z[j]]))<=2.5]
            if len(t)<5 or len({blocks[x] for x,y in t})<2 or len({blocks[y] for x,y in t})<2:t=[]
            ck(set(zip(a[g],b[g]))==set(t),"toy matching")
            rev=key[j,i];p=order[lim[rev]:lim[rev+1]];ar,br,gr,_,_=eligible_donors(p//n,p%n,m,Z,blocks,j,i)
            ck(set(zip(a[g],b[g]))==set(zip(br[gr],ar[gr])),"toy reversal")
def calculate(cell,old,names,M,shape,scale,tag):
    rows=[];errors=[];names_to_idx={n:i for i,n in enumerate(names)};ds=list(v.DESIGNS)
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int)
        n=len(rc);ids=np.ravel_multi_index(rc.T,shape);ck(len(set(ids))==n,"unique cells")
        block=rc[:,0]//5*1000+rc[:,1]//5;key,order,lim=build_geometry(rc)
        m=c.lower_PAVD_fraction.to_numpy();D=m*(1-m);F=c.eta.to_numpy()*D
        Y=np.c_[D,F,c[f"mean{scale}"],c[f"sd{scale}"]]
        ck(np.isfinite(Y).all() and D.min()>0 and (F>=0).all() and (F<=D+1e-10).all(),"moments")
        Z=Y[:,2:];Z=(Z-Z.mean(0))/Z.std(0);p=np.stack([v.v66.weights(rc,d) for d in ds],axis=1)
        oo=old[(old.region==region)&(old.reference=="outside")]
        for species,sub in oo.groupby("species"):
            ix=np.flatnonzero(M[names_to_idx[species],ids]);ck(len(ix)==sub.supported_cells.iloc[0],"focal footprint replay")
            ck(len(ix)>=5 and len(np.unique(rc[ix]//5,axis=0))>=3 and len(np.unique(rc[ix]//10,axis=0))>=2,"focal support")
            mask=np.zeros(n,bool);mask[ix]=True;q=np.stack([v.v66.weights(rc[ix],d) for d in ds],axis=1)
            # Sum ordered pair moments using one orientation with factor 2, and diagonal factor 1.
            full=np.zeros((3,2,4));mass=np.zeros(3);matched=np.zeros((3,3,4));mt=np.zeros(3);diag=np.zeros((3,5))
            for ii,i in enumerate(ix):
                for jj in range(ii,len(ix)):
                    j=ix[jj];k=key[i,j];pairs=order[lim[k]:lim[k+1]]
                    a,b,g,rms,mx=eligible_donors(pairs//n,pairs%n,mask,Z,block,i,j)
                    if not len(a):continue
                    w=q[ii]*q[jj]*(1 if ii==jj else 2);pw=p[a]*p[b];dw=pw/pw.sum(0)
                    obs=(Y[i]+Y[j])*.5;don=(Y[a]+Y[b])*.5
                    G=dw.T@don
                    mass+=w;full[:,0,:]+=w[:,None]*obs;full[:,1,:]+=w[:,None]*G
                    if not g.any():continue
                    tw=pw[g]/pw[g].sum(0);T=tw.T@don[g]
                    mt+=w;matched[:,0,:]+=w[:,None]*obs;matched[:,1,:]+=w[:,None]*G;matched[:,2,:]+=w[:,None]*T
                    diag+=w[:,None]*np.c_[np.full(3,g.sum()),1/(tw**2).sum(0),tw.T@rms[g],tw.T@mx[g],np.full(3,mx[g].max())]
            for _,oldrow in sub.iterrows():
                d=oldrow.design;k=ds.index(d);O,G=full[k]/mass[k]
                delta=O[1]/O[0]-G[1]/G[0];error=max(abs(delta-oldrow.eta_delta),abs(mass[k]-oldrow.mass),abs((O[2]-G[2])-oldrow[f"mean{scale}"])/(1+abs(oldrow[f"mean{scale}"])),abs((O[3]-G[3])-oldrow[f"sd{scale}"])/(1+abs(oldrow[f"sd{scale}"])))
                ck(error<1e-10,"V73A exact outside replay");errors.append(float(error))
                a={"region":region,"species":species,"family":oldrow.family,"genus":oldrow.genus,"design":d,"mass_G":mass[k],"mass_T":mt[k],"admitted":bool(mt[k]>=.80-1e-12),"original_eta_delta":delta}
                if mt[k]>0:
                    o,g,t=matched[k]/mt[k];eta=np.array([o[1]/o[0],g[1]/g[0],t[1]/t[0]])
                    a.update(O_G=eta[0]-eta[1],G_T=eta[1]-eta[2],O_T=eta[0]-eta[2],terrainSD_O_G=o[3]-g[3],terrainSD_O_T=o[3]-t[3],elevation_O_G=o[2]-g[2],elevation_O_T=o[2]-t[2],**dict(zip(["donors","ESS","RMS","weighted_max","mean_pair_max"],diag[k]/mt[k])))
                    ck(abs(a["O_T"]-a["O_G"]-a["G_T"])<1e-12,"decomposition")
                rows.append(a)
        print("V74_REGION",tag,scale,region,len(oo),flush=True)
    d=pd.DataFrame(rows);ck(len(d)==len(old[old.reference=="outside"]),"outside roster count")
    R.setdefault("replay",{})[tag+"_"+str(scale)]=max(errors)
    return d
def summarize(d,original,tag):
    results={};rng=np.random.default_rng(20261202)
    for design,q in d.groupby("design"):
        a=q[q.admitted].copy();support=[]
        for region,b in q.groupby("region"):
            x=a[a.region==region];support.append({"region":region,"original":len(b),"retained":len(x),"families":x.family.nunique(),"pass":bool(len(x)>=20 and x.family.nunique()>=5 and len(x)>=.7*len(b))})
        info={"support":support,"support_pass":all(x["pass"] for x in support),"mass_quantiles":np.quantile(q.mass_T,[0,.25,.5,.75,1]).tolist()}
        if info["support_pass"]:
            w=weights(a);y=a.O_T.to_numpy()
            fields=["O_G","G_T","O_T","terrainSD_O_G","terrainSD_O_T","elevation_O_G","elevation_O_T","RMS","ESS","donors"]
            means=dict(zip(fields,(w@a[fields].to_numpy()).tolist()))
            rg={r:float(weights(b)@b.O_T.to_numpy()) for r,b in a.groupby("region")}
            omit_r={r:float(weights(a[a.region!=r])@a.loc[a.region!=r,"O_T"].to_numpy()) for r in rg}
            omit_f={f:float(weights(a[a.family!=f])@a.loc[a.family!=f,"O_T"].to_numpy()) for f in a.family.unique()}
            gs=sorted(a.genus.unique());lk={g:i for i,g in enumerate(gs)};g=np.array([lk[s] for s in a.genus]);draw=rng.multinomial(len(gs),np.full(len(gs),1/len(gs)),size=9999)
            boot=[]
            for r in rg:
                m=a.region.to_numpy()==r;den=np.bincount(g[m],weights=w[m],minlength=len(gs));num=np.bincount(g[m],weights=w[m]*y[m],minlength=len(gs));ds=draw@den
                boot.append(np.divide(draw@num,ds,out=np.full(len(ds),np.nan),where=ds>0))
            b=np.mean(boot,axis=0);b=b[np.isfinite(b)];ck(len(b)>=9500,"bootstrap support");ci=np.quantile(b,[.025,.975])
            info.update(means=means,regions=rg,omit_region=omit_r,omit_family=omit_f,interval=ci.tolist(),screen=bool(means["O_T"]>0 and sum(v>0 for v in rg.values())>=3 and min(omit_r.values())>0 and min(omit_f.values())>0 and ci[0]>0))
        results[design]=info
    # Suppress ecological outcome values in failed design summaries; retain support and balance counts only.
    support_cols=["region","species","family","genus","design","mass_G","mass_T","admitted"]
    d[support_cols].to_csv(OUT/f"{tag}_support.csv",index=False)
    good={k for k,vv in results.items() if vv["support_pass"]}
    if good:d[d.design.isin(good)&d.admitted].to_csv(OUT/f"{tag}_admitted.csv",index=False)
    return results
def main():
    test();raw=Path("v73a.zip").read_bytes();ck(sha(raw)=="f77aa690ce5beccc92f7b57725ddc75abd9eb2f63f582630aed4e00fda875775","archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"CRC")
        full=read(z,"full_cell_terrain.csv","29c348caf09d6e92ca942cbcee39427685fc635435ae4a2713b331f1cac69a17")
        fr=read(z,"full_range_terrain.csv","7ff7aca13c0fdf8ef1949b87ec50358376497c0fb97be5f074606e05ac3a6fcc")
        common=read(z,"common_cell_terrain.csv","f47d678833994466993b83415b0dd4d702ef14857d1d42b4a4912c0a2baea1f3")
        cr=read(z,"common_range_terrain.csv","3c04b50d32a97eb171da6ee685573385ac8dd03bfc5b89889dbe124d1cea99ad")
    ck(len(full)==2487 and len(common)==2477 and len(fr)==len(cr)==940,"frame")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"maps")
    ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","metadata")
    R["status"]="MATCH";save()
    f=calculate(full,fr,names,M,shape,10,"full");R["full10"]=summarize(f,fr,"full10");save()
    a=calculate(common,cr,names,M,shape,5,"common");b=calculate(common,cr,names,M,shape,10,"common")
    keys=["region","species","design"];joint=a[keys+["admitted"]].merge(b[keys+["admitted"]],on=keys,validate="one_to_one",suffixes=("_5","_10"))
    joint["shared"]=joint.admitted_5&joint.admitted_10
    for scale,d in [(5,a),(10,b)]:
        d=d.merge(joint[keys+["shared"]],on=keys,validate="one_to_one")
        d["admitted"]=d.shared
        R["common"+str(scale)]=summarize(d,cr,"common"+str(scale))
    R["screen"]=all(vv.get("screen",False) for vv in R["full10"].values()) and all(vv.get("means",{}).get("O_T",0)>0 for k in ["common5","common10"] for vv in R[k].values())
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
