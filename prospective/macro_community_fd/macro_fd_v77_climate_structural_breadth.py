"""V77 fixed-frame climate/structure environmental breadth; see frozen protocol."""
import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v76_cross_scale_environmental_breadth as b
j=b.j;h=b.h;v=b.v;ck=h.ck;sha=h.sha
OUT=Path("v77_climate_structural_breadth");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"002c56df5ac37a53e9601375b4a96cede023bf27"}
CLIM=["bio1","bio4","bio5","bio6","bio12","bio15"]
FIELDS=CLIM+["C_T","C_P","C","S_E","S_V","F_E","F_V","S_E_minus_C","S_V_minus_C","F_E_minus_C","F_V_minus_C"]
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V77_STAGE",R["status"],flush=True)
def pair(mu,L,replay,a,c):
    return np.concatenate([.5*(mu[a]-mu[c])**2,.5*(L[a]+L[c]),.5*(replay[a]+replay[c])],axis=-1)
def calc(rc,mu,L,replay,ix,p,q,geo):
    n=len(rc);key,order,lim=geo;mask=np.zeros(n,bool);mask[ix]=True
    O=np.zeros((p.shape[1],14));G=O.copy();mass=np.zeros(p.shape[1])
    for ii,i in enumerate(ix):
        for jj in range(ii,len(ix)):
            k=key[i,ix[jj]];pairs=order[lim[k]:lim[k+1]]
            a,c=pairs//n,pairs%n;keep=~mask[a]&~mask[c];a,c=a[keep],c[keep]
            if not len(a):continue
            w=q[ii]*q[jj]*(1 if ii==jj else 2)
            pw=p[a]*p[c];pw/=pw.sum(0)
            O+=w[:,None]*pair(mu,L,replay,i,ix[jj]);G+=w[:,None]*(pw.T@pair(mu,L,replay,a,c));mass+=w
    ck((mass>0).all(),"positive mass")
    return O/mass[:,None],G/mass[:,None],mass
def toy():
    rng=np.random.default_rng(99);rc=np.array([(a,c) for a in range(4) for c in range(4)]);n=len(rc)
    mu=rng.random((n,8));L=rng.random((n,2));rr=rng.random((n,4));ix=np.array([0,1,4,5])
    p=rng.uniform(.1,1,(n,3));p/=p.sum(0);q=rng.uniform(.1,1,(len(ix),3));q/=q.sum(0)
    O,G,m=calc(rc,mu,L,rr,ix,p,q,h.build_geometry(rc))
    oo=np.zeros_like(O);gg=np.zeros_like(G);mm=np.zeros_like(m)
    for ii,i in enumerate(ix):
        for jj,c in enumerate(ix):
            ds=[(a,k) for a in range(n) for k in range(n) if a not in ix and k not in ix and np.array_equal(rc[k]-rc[a],rc[c]-rc[i])]
            if not ds:continue
            a,k=np.array(ds).T;pw=p[a]*p[k];pw/=pw.sum(0);w=q[ii]*q[jj]
            oo+=w[:,None]*pair(mu,L,rr,i,c);gg+=w[:,None]*(pw.T@pair(mu,L,rr,a,k));mm+=w
    ck(max(abs(O-oo/mm[:,None]).max(),abs(G-gg/mm[:,None]).max(),abs(m-mm).max())<1e-12,"toy")
def calculate(cell,old,prior,names,M,shape,scale,tag):
    rows=[];err=[];ds=list(v.DESIGNS);idx={n:i for i,n in enumerate(names)}
    prev=prior.set_index(["region","species","design","axis"],verify_integrity=True)
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int);ids=np.ravel_multi_index(rc.T,shape)
        geo=h.build_geometry(rc);m=c.lower_PAVD_fraction.to_numpy();D=m*(1-m);F=D*c.eta.to_numpy();e=c[f"mean{scale}"].to_numpy();s=c[f"sd{scale}"].to_numpy()
        mu=np.column_stack([e,m,c[CLIM].to_numpy()]);L=np.column_stack([s*s,F]);rr=np.column_stack([D,F,e,s])
        ck(np.isfinite(np.column_stack([mu,L,rr])).all() and (D>0).all() and (F>=0).all() and (F<=D+1e-10).all(),"moments")
        p=np.stack([v.v66.weights(rc,d) for d in ds],axis=1)
        bg=p.T@(mu**2)-(p.T@mu)**2;wbg=p.T@L;tbg=bg[:,:2]+wbg;ck((bg>0).all() and (wbg>0).all(),"denominators")
        oo=old[(old.region==region)&(old.reference=="outside")]
        for species,sub in oo.groupby("species"):
            ix=np.flatnonzero(M[idx[species],ids]);ck(len(ix)==sub.supported_cells.iloc[0],"footprint")
            q=np.stack([v.v66.weights(rc[ix],d) for d in ds],axis=1);O,G,mass=calc(rc,mu,L,rr,ix,p,q,geo)
            for _,o0 in sub.iterrows():
                k=ds.index(o0.design);o,g=O[k],G[k]
                eta=o[11]/o[10]-g[11]/g[10]
                rerr=max(abs(eta-o0.eta_delta),abs(mass[k]-o0.mass),abs(o[12]-g[12]-o0[f"mean{scale}"])/(1+abs(o0[f"mean{scale}"])),abs(o[13]-g[13]-o0[f"sd{scale}"])/(1+abs(o0[f"sd{scale}"])))
                ck(rerr<1e-10 and mass[k]>=.95-1e-12,"V73A replay");err.append(float(rerr))
                rel=(o[:8]-g[:8])/bg[k];tot=((o[:2]+o[8:10])-(g[:2]+g[8:10]))/tbg[k]
                for a,axis in enumerate(b.AXES):
                    priorrow=prev.loc[(region,species,o0.design,axis)]
                    vals={"B_O":o[a],"B_G":g[a],"W_O":o[8+a],"W_G":g[8+a],"T_O":o[a]+o[8+a],"T_G":g[a]+g[8+a],"B_bg":bg[k,a],"W_bg":wbg[k,a],"T_bg":tbg[k,a],"relative_B":rel[a],"delta_T":tot[a],"mass":mass[k],"delta_B":(o[a]-g[a])/tbg[k,a],"delta_W":(o[8+a]-g[8+a])/tbg[k,a],"relative_W":(o[8+a]-g[8+a])/wbg[k,a]}
                    re=max(abs(value-priorrow[n])/(1+abs(priorrow[n])) for n,value in vals.items())
                    ck(re<1e-10,"V76 moment replay");err.append(float(re))
                climate=rel[2:];ct=climate[:4].mean();cp=climate[4:].mean();cc=(ct+cp)/2
                r=dict(region=region,species=species,family=o0.family,genus=o0.genus,design=o0.design,mass=mass[k],eta_delta=eta,**dict(zip(CLIM,climate)),C_T=ct,C_P=cp,C=cc,S_E=rel[0],S_V=rel[1],F_E=tot[0],F_V=tot[1],S_E_minus_C=rel[0]-cc,S_V_minus_C=rel[1]-cc,F_E_minus_C=tot[0]-cc,F_V_minus_C=tot[1]-cc)
                for a,name in enumerate(CLIM,2):
                    r[name+"_O"]=o[a];r[name+"_G"]=g[a];r[name+"_bg"]=bg[k,a]
                rows.append(r)
        print("V77_REGION",tag,region,len(oo),flush=True)
    d=pd.DataFrame(rows);ck(len(d)==463 and not d.duplicated(["region","species","design"]).any(),"roster")
    R.setdefault("replay",{})[tag]=max(err);d.to_csv(OUT/f"{tag}_climate_structural.csv",index=False);return d
def summarize(d):
    rng=np.random.default_rng(20261202);out={}
    for design,g in d.groupby("design"):
        w=h.weights(g);raw={r:{k:float(h.weights(a)@a[k]) for k in [c+s for c in CLIM for s in ["_O","_G","_bg"]]} for r,a in g.groupby("region")}
        out[design]=dict(rows=len(g),means={k:float(w@g[k]) for k in FIELDS},raw_regional=raw,screens={k:j.screen(g,g[k].to_numpy(),w,rng) for k in FIELDS})
    return out
def main():
    toy();raw=Path("v73a.zip").read_bytes();ck(sha(raw)=="f77aa690ce5beccc92f7b57725ddc75abd9eb2f63f582630aed4e00fda875775","V73A hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"CRC");full=h.read(z,"full_cell_terrain.csv","29c348caf09d6e92ca942cbcee39427685fc635435ae4a2713b331f1cac69a17");fr=h.read(z,"full_range_terrain.csv","7ff7aca13c0fdf8ef1949b87ec50358376497c0fb97be5f074606e05ac3a6fcc")
        common=h.read(z,"common_cell_terrain.csv","f47d678833994466993b83415b0dd4d702ef14857d1d42b4a4912c0a2baea1f3");cr=h.read(z,"common_range_terrain.csv","3c04b50d32a97eb171da6ee685573385ac8dd03bfc5b89889dbe124d1cea99ad")
    raw=Path("v76.zip").read_bytes();ck(sha(raw)=="7d11d95abb6eac09a3b5956a0f58d1bfa53a575a9a6538d5e57c807bdec4d88a","V76 hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"CRC V76");prior={tag:h.read(z,tag+"_breadth.csv",digest) for tag,digest in [("full10","56d1e40e4e211ee0d02dd06725cb0ade640497ce6f9c6e1b6904d6af5590c6c4"),("common5","22dd6ebd9457fe318666c96101ac0b536a7bfacb6e9892c1c52b8802b5f78811"),("common10","277461050bbad8314dafd5eadaf7d1a7d9b846b6d74083efe0e3ac6462c6029d")]}
    ck(len(full)==2487 and len(common)==2477 and len(fr)==len(cr)==940 and all(len(a)==926 for a in prior.values()),"frames")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"maps");ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","metadata")
    R["status"]="MOMENTS";save();results={}
    for tag,cell,old,scale in [("full10",full,fr,10),("common5",common,cr,5),("common10",common,cr,10)]:
        results[tag]=summarize(calculate(cell,old,prior[tag],names,M,shape,scale,tag));R["results"]=results;save()
    primary=results["full10"]["cell"]["screens"];screen={}
    for k in FIELDS:
        screen[k]={label:bool(primary[k][label] and all(s*a["means"][k]>0 for f in results.values() for a in f.values())) for s,label in [(1,"positive"),(-1,"negative")]}
    R["screens"]=screen;R["both_coarse_advantage"]=all(screen[k]["positive"] for k in ["S_E_minus_C","S_V_minus_C"]);R["both_total_advantage"]=all(screen[k]["positive"] for k in ["F_E_minus_C","F_V_minus_C"]);R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
