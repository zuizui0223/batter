"""V79 climate-orthogonal coarse multidimensional environmental breadth."""
import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v78_fine_climate_breadth as a
j=a.j;h=a.h;v=a.v;ck=h.ck;sha=h.sha;CLIM=a.CLIM
OUT=Path("v79_orthogonal_breadth");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"beaf18812be0bae6566d3a0619be41e0d556f564"}
FIELDS=["climate_trace","structure_trace","full_trace","elevation_residual","PAVD_residual","structure_minus_climate","effective_dimension"]
TRIU=np.triu_indices(8)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V79_STAGE",R["status"],flush=True)
def root(A):
    ev,Q=np.linalg.eigh(A);ck(ev[0]>0 and ev[0]/ev[-1]>=1e-8,"background conditioning")
    return (Q*ev**(-.5))@Q.T,float(ev[-1]/ev[0])
def project(x,p):
    mu=p@x;var=p@((x-mu)**2);ck((var>0).all(),"background variance")
    y=(x-mu)/np.sqrt(var);C=y[:,:6];S=y[:,6:]
    CC=C.T@(p[:,None]*C);CS=C.T@(p[:,None]*S);SS=S.T@(p[:,None]*S)
    WC,kc=root(CC);r=S-C@np.linalg.solve(CC,CS)
    RR=r.T@(p[:,None]*r);WR,kr=root(RR);z=np.column_stack([C@WC,r@WR]);sd=np.sqrt(np.diag(RR));rr=r/sd
    error=max(np.max(abs(z.T@(p[:,None]*z)-np.eye(8))),np.max(abs(C.T@(p[:,None]*r))),np.max(abs(RR-(SS-CS.T@np.linalg.solve(CC,CS)))),np.max(abs(p@z)))
    ck(error<1e-9,"projection identity")
    return z,rr,var,{"condition_climate":kc,"condition_structure":kr,"retained_structure_variance":np.diag(RR).tolist(),"max_identity_error":float(error)}
def pair(z,r,x,f,i,k):
    dz=z[i]-z[k]
    return np.concatenate([.5*dz[...,TRIU[0]]*dz[...,TRIU[1]],.5*(r[i]-r[k])**2,.5*(x[i]-x[k])**2,.5*(f[i]+f[k])],axis=-1)
def calc(rc,z,r,x,f,ix,p,q,geo):
    n=len(rc);key,order,lim=geo;mask=np.zeros(n,bool);mask[ix]=True
    O=np.zeros(48);G=O.copy();mass=0.
    for ii,i in enumerate(ix):
        for jj in range(ii,len(ix)):
            k=key[i,ix[jj]];pairs=order[lim[k]:lim[k+1]]
            aa,bb=pairs//n,pairs%n;keep=~mask[aa]&~mask[bb];aa,bb=aa[keep],bb[keep]
            if not len(aa):continue
            w=q[ii]*q[jj]*(1 if ii==jj else 2);pw=p[aa]*p[bb];pw/=pw.sum()
            O+=w*pair(z,r,x,f,i,ix[jj]);G+=w*(pw@pair(z,r,x,f,aa,bb));mass+=w
    ck(mass>0,"positive mass")
    return O/mass,G/mass,mass
def unpack(row):
    M=np.zeros((8,8));M[TRIU]=row[:36];M[(TRIU[1],TRIU[0])]=row[:36];ev=np.linalg.eigvalsh(M)
    ck(ev[0]>=-1e-10 and np.trace(M)>0 and np.sum(M*M)>0,"positive pair scatter")
    c=np.trace(M[:6,:6])/6;s=np.trace(M[6:,6:])/2;full=np.trace(M)/8
    ck(abs(full-(6*c+2*s)/8)<1e-12,"trace identity")
    eff=np.trace(M)**2/(8*np.sum(M*M));ck(0<eff<=1+1e-10,"effective dimension")
    return np.array([c,s,full,row[36],row[37],s-c,eff])
def toy():
    rng=np.random.default_rng(124);rc=np.array([(i,k) for i in range(5) for k in range(5)]);n=len(rc)
    x=rng.normal(size=(n,8));x[:,6]+=x[:,0];x[:,7]-=.7*x[:,1];f=rng.random((n,2));ix=np.array([0,1,5,6]);p=rng.uniform(.1,1,n);p/=p.sum();q=rng.uniform(.1,1,len(ix));q/=q.sum()
    z,r,_,_=project(x,p)
    O,G,m=calc(rc,z,r,x,f,ix,p,q,h.build_geometry(rc));oo=np.zeros(48);gg=oo.copy();mm=0.
    for ii,i in enumerate(ix):
        for jj,k in enumerate(ix):
            ds=[(aa,bb) for aa in range(n) for bb in range(n) if aa not in ix and bb not in ix and np.array_equal(rc[bb]-rc[aa],rc[k]-rc[i])]
            if not ds:continue
            aa,bb=np.array(ds).T;pw=p[aa]*p[bb];pw/=pw.sum();w=q[ii]*q[jj]
            oo+=w*pair(z,r,x,f,i,k);gg+=w*(pw@pair(z,r,x,f,aa,bb));mm+=w
    ck(max(abs(O-oo/mm).max(),abs(G-gg/mm).max(),abs(m-mm))<1e-12,"literal pair toy");unpack(O);unpack(G)
def calculate(cell,old,prior,names,M,shape,scale,tag):
    rows=[];err=[];idx={n:i for i,n in enumerate(names)}
    pr=prior.set_index(["region","species","design"],verify_integrity=True)
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int);ids=np.ravel_multi_index(rc.T,shape);geo=h.build_geometry(rc)
        m=c.lower_PAVD_fraction.to_numpy();D=m*(1-m);F=D*c.eta.to_numpy();f=np.c_[D,F]
        x=c[CLIM+[f"mean{scale}","lower_PAVD_fraction"]].to_numpy()
        ck(np.isfinite(np.c_[x,f]).all() and (D>0).all() and (F>=0).all() and (F<=D+1e-10).all(),"finite source")
        oo=old[old.region==region]
        for design,sub in oo.groupby("design"):
            p=v.v66.weights(rc,design);z,r,bg,diag=project(x,p);R.setdefault("background",{}).setdefault(tag,{})[region+"_"+design]=diag
            for _,o0 in sub.iterrows():
                species=o0.species;ix=np.flatnonzero(M[idx[species],ids]);ck(len(ix)>=5,"footprint")
                q=v.v66.weights(rc[ix],design);O,G,mass=calc(rc,z,r,x,f,ix,p,q,geo)
                pv=pr.loc[(region,species,design)];eta=O[47]/O[46]-G[47]/G[46];raw=(O[38:46]-G[38:46])/bg
                re=max(abs(mass-o0.mass),abs(mass-pv.mass),abs(eta-o0.eta_delta),abs(eta-pv.eta_delta),abs(raw[6]-pv.S_E),abs(raw[7]-pv.S_V))
                for k,name in enumerate(CLIM):
                    for value,expected in [(O[38+k],pv[name+"_O"]),(G[38+k],pv[name+"_G"]),(bg[k],pv[name+"_bg"]),(O[38+k],o0[name+"_B_O"]),(G[38+k],o0[name+"_B_G"]),(bg[k],o0[name+"_B_bg"])]:
                        re=max(re,abs(value-expected)/(1+abs(expected)))
                ck(re<1e-10 and mass>=.95-1e-12,"prior pair replay");err.append(float(re))
                u,w=unpack(O),unpack(G)
                row=dict(region=region,species=species,family=o0.family,genus=o0.genus,design=design,mass=mass,eta_delta=eta,S_E=raw[6],S_V=raw[7])
                for k,name in enumerate(FIELDS):row.update({name+"_O":u[k],name+"_G":w[k],name:u[k]-w[k]})
                for t,(i,k) in enumerate(zip(*TRIU)):row.update({f"M_O_{i}_{k}":O[t],f"M_G_{i}_{k}":G[t]})
                rows.append(row)
        print("V79_REGION",tag,region,len(oo),flush=True)
    d=pd.DataFrame(rows);ck(len(d)==463 and not d.duplicated(["region","species","design"]).any(),"roster")
    R.setdefault("replay",{})[tag]=max(err);d.to_csv(OUT/f"{tag}_orthogonal.csv",index=False);return d
def summarize(d):
    rng=np.random.default_rng(20261202);out={}
    for design,g in d.groupby("design"):
        w=h.weights(g)
        out[design]=dict(rows=len(g),means={k:float(w@g[k]) for k in FIELDS},observed={k:float(w@g[k+"_O"]) for k in FIELDS},reference={k:float(w@g[k+"_G"]) for k in FIELDS},screens={k:j.screen(g,g[k].to_numpy(),w,rng) for k in FIELDS})
    return out
def main():
    toy();raw=Path("v78.zip").read_bytes();ck(sha(raw)=="0ea10c6f995336a24b3235c633858fabd42dc2a7dac4a6305c299dbc4b5a1dcd","V78 archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as zz:
        ck(zz.testzip() is None,"CRC");full=h.read(zz,"full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95");common=h.read(zz,"common_cell_climate.csv","71ceaa59b9aa182cdcf96bf7f2f7f328a42da2942f241e017e092f76028a5cdd")
        old={tag:h.read(zz,tag+"_fine_climate.csv",digest) for tag,digest in [("full10","c68873da18bce77de3df2c7e662f90dc6e20061e0694f056fc262aeced9e35bd"),("common5","c420c3c7091d0bf9e2cc241edb17627d178290efd4acad874176e6e0f22b909b"),("common10","21b5cad06b96d91b9e918d9a35f5ae13b9bf1ce0ef8c12429afdf70e8551de07")]}
    raw=Path("v77.zip").read_bytes();ck(sha(raw)=="fb61f11e37d7241cb419edf42038862aaebd16b4abc33b18b274fa1a00dae1fe","V77 archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as zz:
        ck(zz.testzip() is None,"CRC V77");prior={tag:h.read(zz,tag+"_climate_structural.csv",digest) for tag,digest in [("full10","81fc2672fc56872b17cc4a9b1f2cb43b888641dc16ca06fb7376c76f457b7919"),("common5","a4a811ca88bb2a23f42221afa0800793998bd9a58af46c3bd371f2b3ae3884bc"),("common10","0351d48f2709dfb4423b6a42eba78d954c0bcf89b6e6bcb28e655d93238958a9")]}
    ck(len(full)==2487 and len(common)==2477 and all(len(a)==463 for a in list(old.values())+list(prior.values())),"frames")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"maps");ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","metadata")
    R["status"]="MOMENTS";save();results={}
    for tag,cell,scale in [("full10",full,10),("common5",common,5),("common10",common,10)]:
        results[tag]=summarize(calculate(cell,old[tag],prior[tag],names,M,shape,scale,tag));R["results"]=results;save()
    primary=results["full10"]["cell"]["screens"]
    R["screens"]={k:{label:bool(primary[k][label] and all(s*a["means"][k]>0 for f in results.values() for a in f.values())) for s,label in [(1,"positive"),(-1,"negative")]} for k in FIELDS}
    R["joint_projected_structure"]=all(R["screens"][k]["positive"] for k in ["structure_trace","elevation_residual","PAVD_residual"]);R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
