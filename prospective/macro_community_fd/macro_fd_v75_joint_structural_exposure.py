"""V75 exact-displacement joint structural exposure on frozen V73A frame."""
import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v74_terrain_matched_exposure as h
v=h.v
OUT=Path("v75_joint_exposure");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"bc7e4181a67b8e2c14580cad4530767a5881c556"}
ck=h.ck;sha=h.sha
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+"\n")
    print("V75_STAGE",R["status"],flush=True)
TRANS=["rank","median","upper_quartile"]
def joint(o,g):
    x,y,j=o;u,w,k=g
    co=j-x*y;cg=k-u*w
    c1=(x-u)*(y+w)/2;c2=(y-w)*(x+u)/2;dc=co-cg
    ck(abs(j-k-c1-c2-dc)<1e-12,"decomposition")
    return dict(X_O=x,X_G=u,Y_O=y,Y_G=w,J_O=j,J_G=k,K_O=co,K_G=cg,delta_X=x-u,delta_Y=y-w,delta_J=j-k,contribution_X=c1,contribution_Y=c2,delta_K=dc)
def compute(rc,Y,ix,p,q):
    n=len(rc);key,order,lim=h.build_geometry(rc);return calc_cached(n,key,order,lim,Y,ix,p,q)
def calc_cached(n,key,order,lim,Y,ix,p,q):
    mask=np.zeros(n,bool);mask[ix]=True
    O=np.zeros((p.shape[1],Y.shape[1]));G=O.copy();mass=np.zeros(p.shape[1])
    for ii,i in enumerate(ix):
        for jj in range(ii,len(ix)):
            j=ix[jj];k=key[i,j];pairs=order[lim[k]:lim[k+1]]
            a,b=pairs//n,pairs%n;keep=~mask[a]&~mask[b];a,b=a[keep],b[keep]
            if not len(a):continue
            w=q[ii]*q[jj]*(1 if ii==jj else 2)
            pw=p[a]*p[b];dw=pw/pw.sum(0)
            obs=(Y[i]+Y[j])*.5;don=(Y[a]+Y[b])*.5
            O+=w[:,None]*obs;G+=w[:,None]*(dw.T@don);mass+=w
    ck((mass>0).all(),"positive mass")
    return O/mass[:,None],G/mass[:,None],mass
def test():
    rc=np.array([(i,j) for i in range(4) for j in range(4)]);n=len(rc)
    rng=np.random.default_rng(17);x=rng.random(n);y=rng.random(n);Y=np.c_[x,y,x*y];ix=np.array([0,1,4,5])
    p=rng.uniform(.1,1,(n,3));p/=p.sum(0);q=rng.uniform(.1,1,(len(ix),3));q/=q.sum(0)
    O,G,m=compute(rc,Y,ix,p,q)
    oo=np.zeros_like(O);gg=np.zeros_like(G);mm=np.zeros(3)
    for ii,i in enumerate(ix):
        for jj,j in enumerate(ix):
            donors=[(a,b) for a in range(n) for b in range(n) if a not in ix and b not in ix and np.array_equal(rc[b]-rc[a],rc[j]-rc[i])]
            if not donors:continue
            a,b=np.array(donors).T;pw=p[a]*p[b];pw/=pw.sum(0);w=q[ii]*q[jj]
            oo+=w[:,None]*(Y[i]+Y[j])*.5;gg+=w[:,None]*(pw.T@((Y[a]+Y[b])*.5));mm+=w
    ck(max(abs(O-oo/mm[:,None]).max(),abs(G-gg/mm[:,None]).max(),abs(m-mm).max())<1e-12,"literal toy")
    # Changing focal enumeration order does not change a symmetric ordered-pair average.
    a,b,c=compute(rc,Y,ix[::-1],p,q[::-1]);ck(max(abs(a-O).max(),abs(b-G).max(),abs(c-m).max())<1e-12,"reversal toy")
    for o,g in zip(O,G):joint(o,g)
def calculate(cell,old,names,M,shape,scale,tag):
    rows=[];errors=[];ds=list(v.DESIGNS);idx={n:i for i,n in enumerate(names)}
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int);n=len(rc)
        ids=np.ravel_multi_index(rc.T,shape);ck(len(set(ids))==n,"unique frame")
        key,order,lim=h.build_geometry(rc)
        m=c.lower_PAVD_fraction.to_numpy();D=m*(1-m);F=D*c.eta.to_numpy()
        ck((D>0).all() and (F>=0).all() and (F<=D+1e-10).all(),"bounded")
        x=(c[f"sd{scale}"].rank(method="average").to_numpy()-.5)/n
        y=(c.eta.rank(method="average").to_numpy()-.5)/n
        vectors=[(x,y),((x>.5).astype(float),(y>.5).astype(float)),((x>.75).astype(float),(y>.75).astype(float))]
        Y=np.column_stack([D,F,c[f"mean{scale}"],c[f"sd{scale}"]]+[a for u,w in vectors for a in (u,w,u*w)])
        ck(np.isfinite(Y).all(),"finite moments")
        p=np.stack([v.v66.weights(rc,d) for d in ds],axis=1)
        oo=old[(old.region==region)&(old.reference=="outside")]
        for species,sub in oo.groupby("species"):
            ix=np.flatnonzero(M[idx[species],ids]);ck(len(ix)==sub.supported_cells.iloc[0],"footprint")
            q=np.stack([v.v66.weights(rc[ix],d) for d in ds],axis=1)
            O,G,mass=calc_cached(n,key,order,lim,Y,ix,p,q)
            for _,oldrow in sub.iterrows():
                k=ds.index(oldrow.design);o,g=O[k],G[k];delta=o[1]/o[0]-g[1]/g[0]
                err=max(abs(delta-oldrow.eta_delta),abs(mass[k]-oldrow.mass),abs(o[2]-g[2]-oldrow[f"mean{scale}"])/(1+abs(oldrow[f"mean{scale}"])),abs(o[3]-g[3]-oldrow[f"sd{scale}"])/(1+abs(oldrow[f"sd{scale}"])))
                ck(err<1e-10 and mass[k]>=.95-1e-12,"V73A replay");errors.append(float(err))
                for j,tr in enumerate(TRANS):
                    rows.append(dict(region=region,species=species,family=oldrow.family,genus=oldrow.genus,design=oldrow.design,transform=tr,mass=mass[k],eta_delta=delta,**joint(o[4+3*j:7+3*j],g[4+3*j:7+3*j])))
        print("V75_REGION",tag,region,len(oo),flush=True)
    d=pd.DataFrame(rows);ck(len(d)==1389 and not d.duplicated(["region","species","design","transform"]).any(),"roster")
    R.setdefault("replay",{})[tag]=max(errors);d.to_csv(OUT/f"{tag}_joint.csv",index=False);return d
def screen(q,y,w,rng):
    gs=sorted(q.genus.unique());lk={g:i for i,g in enumerate(gs)};g=np.array([lk[s] for s in q.genus]);draw=rng.multinomial(len(gs),np.full(len(gs),1/len(gs)),size=9999)
    regions=sorted(q.region.unique());boot=[];reg={}
    for r in regions:
        m=q.region.to_numpy()==r
        den=np.bincount(g[m],weights=w[m],minlength=len(gs));num=np.bincount(g[m],weights=w[m]*y[m],minlength=len(gs));ds=draw@den
        boot.append(np.divide(draw@num,ds,out=np.full(len(ds),np.nan),where=ds>0))
        reg[r]=float(w[m]@y[m]/w[m].sum())
    z=np.mean(boot,axis=0);z=z[np.isfinite(z)];ck(len(z)>=9500,"bootstrap support")
    ci=np.quantile(z,[.025,.975])
    omit={}
    for col in ["region","family"]:
        omit[col]={}
        for key in sorted(q[col].unique()):
            m=q[col].to_numpy()!=key;a=q.loc[m]
            if a.region.nunique() != (3 if col=="region" else 4):
                omit[col][key]=None;continue
            omit[col][key]=float(h.weights(a)@y[m])
    mean=float(w@y);values=[x for d in omit.values() for x in d.values()]
    def direction(s):
        return s*mean>0 and sum(s*x>0 for x in reg.values())>=3 and all(x is not None and s*x>0 for x in values) and (ci[0]>0 if s>0 else ci[1]<0)
    return dict(mean=mean,regions=reg,omit=omit,interval=ci.tolist(),positive=direction(1),negative=direction(-1),resamples=len(z))
def summarize(d):
    rng=np.random.default_rng(20261202);res={}
    fields=["X_O","X_G","Y_O","Y_G","J_O","J_G","K_O","K_G","delta_X","delta_Y","delta_J","contribution_X","contribution_Y","delta_K"]
    for (design,tr),q in d.groupby(["design","transform"]):
        w=h.weights(q);means=dict(zip(fields,(w@q[fields].to_numpy()).tolist()))
        ck(abs(means["delta_J"]-means["contribution_X"]-means["contribution_Y"]-means["delta_K"])<1e-12,"aggregate decomposition")
        res[design+"_"+tr]=dict(rows=len(q),means=means,joint=screen(q,q.delta_J.to_numpy(),w,rng),covariance=screen(q,q.delta_K.to_numpy(),w,rng))
    return res
def main():
    test();raw=Path("v73a.zip").read_bytes();ck(sha(raw)=="f77aa690ce5beccc92f7b57725ddc75abd9eb2f63f582630aed4e00fda875775","archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"CRC")
        full=h.read(z,"full_cell_terrain.csv","29c348caf09d6e92ca942cbcee39427685fc635435ae4a2713b331f1cac69a17")
        fr=h.read(z,"full_range_terrain.csv","7ff7aca13c0fdf8ef1949b87ec50358376497c0fb97be5f074606e05ac3a6fcc")
        common=h.read(z,"common_cell_terrain.csv","f47d678833994466993b83415b0dd4d702ef14857d1d42b4a4912c0a2baea1f3")
        cr=h.read(z,"common_range_terrain.csv","3c04b50d32a97eb171da6ee685573385ac8dd03bfc5b89889dbe124d1cea99ad")
    ck(len(full)==2487 and len(common)==2477 and len(fr)==len(cr)==940,"frame")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"maps")
    ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","metadata")
    R["status"]="MOMENTS";save();results={}
    for tag,cell,old,scale in [("full10",full,fr,10),("common5",common,cr,5),("common10",common,cr,10)]:
        d=calculate(cell,old,names,M,shape,scale,tag);results[tag]=summarize(d);R["results"]=results;save()
    primary=results["full10"]["cell_rank"]
    R["joint_positive"]=bool(primary["joint"]["positive"] and all(a["joint"]["mean"]>0 for b in results.values() for k,a in b.items() if k.endswith("_rank")))
    for sign,label in [(1,"positive"),(-1,"negative")]:
        R["covariance_"+label]=bool(primary["covariance"][label] and all(sign*a["covariance"]["mean"]>0 for b in results.values() for a in b.values()))
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
