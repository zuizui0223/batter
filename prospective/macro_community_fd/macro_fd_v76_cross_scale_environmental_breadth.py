"""V76: physical within-cell variation versus between-cell differences."""
import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v75_joint_structural_exposure as j
h=j.h;v=h.v;ck=h.ck;sha=h.sha
OUT=Path("v76_cross_scale");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"556e2327bef0cfc92b8f98fbe6ffc963e8571922"}
AXES=["elevation","PAVD"]
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+"\n")
    print("V76_STAGE",R["status"],flush=True)
def pairvals(mu,L,replay,a,b):
    B=.5*(mu[a]-mu[b])**2
    W=.5*(L[a]+L[b])
    z=.5*(replay[a]+replay[b])
    return np.concatenate([B,W,z],axis=-1)
def calc(rc,mu,L,replay,ix,p,q,geometry=None):
    n=len(rc);key,order,lim=h.build_geometry(rc) if geometry is None else geometry
    mask=np.zeros(n,bool);mask[ix]=True
    O=np.zeros((p.shape[1],8));G=O.copy();mass=np.zeros(p.shape[1])
    for ii,i in enumerate(ix):
        for jj in range(ii,len(ix)):
            k=key[i,ix[jj]];pairs=order[lim[k]:lim[k+1]]
            a,b=pairs//n,pairs%n;keep=~mask[a]&~mask[b];a,b=a[keep],b[keep]
            if not len(a):continue
            w=q[ii]*q[jj]*(1 if ii==jj else 2)
            pw=p[a]*p[b];pw/=pw.sum(0)
            obs=pairvals(mu,L,replay,i,ix[jj])
            don=pairvals(mu,L,replay,a,b)
            O+=w[:,None]*obs;G+=w[:,None]*(pw.T@don);mass+=w
    ck((mass>0).all(),"positive support")
    return O/mass[:,None],G/mass[:,None],mass
def test():
    rc=np.array([(i,k) for i in range(4) for k in range(4)])
    n=len(rc);rng=np.random.default_rng(91)
    mu=rng.random((n,2));L=rng.random((n,2));r=rng.random((n,4))
    ix=np.array([0,1,4,5]);p=rng.uniform(.1,1,(n,3));p/=p.sum(0);q=rng.uniform(.1,1,(len(ix),3));q/=q.sum(0)
    O,G,m=calc(rc,mu,L,r,ix,p,q)
    oo=np.zeros_like(O);gg=np.zeros_like(G);mm=np.zeros_like(m)
    # Literal ordered focal and donor pairs, separately from the cached algorithm.
    for ii,i in enumerate(ix):
        for jj,k in enumerate(ix):
            donors=[(a,b) for a in range(n) for b in range(n) if a not in ix and b not in ix and np.array_equal(rc[b]-rc[a],rc[k]-rc[i])]
            if not donors:continue
            a,b=np.array(donors).T;pw=p[a]*p[b];pw/=pw.sum(0);w=q[ii]*q[jj]
            oo+=w[:,None]*pairvals(mu,L,r,i,k);gg+=w[:,None]*(pw.T@pairvals(mu,L,r,a,b));mm+=w
    ck(max(abs(O-oo/mm[:,None]).max(),abs(G-gg/mm[:,None]).max(),abs(m-mm).max())<1e-12,"toy ordered enumeration")
    oo,gg,mm=calc(rc,mu,L,r,ix[::-1],p,q[::-1]);ck(max(abs(oo-O).max(),abs(gg-G).max(),abs(mm-m).max())<1e-12,"toy reversal")
    # Two symmetric local draws per endpoint: exact expected pair contrast.
    a=mu[0]+np.array([-1,1])[:,None]*np.sqrt(L[0]);b=mu[1]+np.array([-1,1])[:,None]*np.sqrt(L[1])
    z=pairvals(mu,L,r,0,1);ck(abs(.5*np.mean((a[:,None,:]-b[None,:,:])**2,axis=(0,1))-(z[:2]+z[2:4])).max()<1e-12,"local draw identity")
def calculate(cell,old,names,M,shape,scale,tag):
    rows=[];errs=[];ds=list(v.DESIGNS);idx={n:i for i,n in enumerate(names)}
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int)
        ids=np.ravel_multi_index(rc.T,shape);ck(len(set(ids))==len(rc),"unique frame")
        geo=h.build_geometry(rc)
        m=c.lower_PAVD_fraction.to_numpy();D=m*(1-m);F=D*c.eta.to_numpy();e=c[f"mean{scale}"].to_numpy();s=c[f"sd{scale}"].to_numpy()
        ck((D>0).all() and (F>=0).all() and (F<=D+1e-10).all() and (s>=0).all(),"bounded")
        mu=np.column_stack([e,m]);L=np.column_stack([s*s,F]);r=np.column_stack([D,F,e,s])
        ck(np.isfinite(np.column_stack([mu,L,r])).all(),"finite inputs")
        p=np.stack([v.v66.weights(rc,d) for d in ds],axis=1)
        Bbg=p.T@(mu**2)-(p.T@mu)**2;Wbg=p.T@L;Tbg=Bbg+Wbg
        ck((Bbg>0).all() and (Wbg>0).all(),"positive regional denominators")
        oo=old[(old.region==region)&(old.reference=="outside")]
        for species,sub in oo.groupby("species"):
            ix=np.flatnonzero(M[idx[species],ids]);ck(len(ix)==sub.supported_cells.iloc[0],"footprint")
            q=np.stack([v.v66.weights(rc[ix],d) for d in ds],axis=1)
            O,G,mass=calc(rc,mu,L,r,ix,p,q,geo)
            for _,oldrow in sub.iterrows():
                k=ds.index(oldrow.design);o,g=O[k],G[k]
                delta=o[5]/o[4]-g[5]/g[4]
                err=max(abs(delta-oldrow.eta_delta),abs(mass[k]-oldrow.mass),abs(o[6]-g[6]-oldrow[f"mean{scale}"])/(1+abs(oldrow[f"mean{scale}"])),abs(o[7]-g[7]-oldrow[f"sd{scale}"])/(1+abs(oldrow[f"sd{scale}"])))
                ck(err<1e-10 and mass[k]>=.95-1e-12,"V73A replay");errs.append(float(err))
                for a,axis in enumerate(AXES):
                    bo,bg=o[a],g[a];wo,wg=o[2+a],g[2+a];to,tg=bo+wo,bg+wg
                    b=(bo-bg)/Tbg[k,a];w=(wo-wg)/Tbg[k,a];t=(to-tg)/Tbg[k,a]
                    ck(abs(t-b-w)<1e-12,"normalized decomposition")
                    rows.append(dict(region=region,species=species,family=oldrow.family,genus=oldrow.genus,design=oldrow.design,axis=axis,mass=mass[k],eta_delta=delta,B_O=bo,B_G=bg,W_O=wo,W_G=wg,T_O=to,T_G=tg,B_bg=Bbg[k,a],W_bg=Wbg[k,a],T_bg=Tbg[k,a],delta_B=b,delta_W=w,delta_T=t,relative_B=(bo-bg)/Bbg[k,a],relative_W=(wo-wg)/Wbg[k,a]))
        print("V76_REGION",tag,region,len(oo),flush=True)
    d=pd.DataFrame(rows);ck(len(d)==926 and not d.duplicated(["region","species","design","axis"]).any(),"roster")
    R.setdefault("replay",{})[tag]=max(errs);d.to_csv(OUT/f"{tag}_breadth.csv",index=False)
    return d
def summarize(d):
    rng=np.random.default_rng(20261202);out={}
    for (design,axis),g in d.groupby(["design","axis"]):
        w=h.weights(g)
        fields=["delta_B","delta_W","delta_T","relative_B","relative_W"]
        means={col:float(w@g[col]) for col in fields}
        ck(abs(means["delta_T"]-means["delta_B"]-means["delta_W"])<1e-12,"aggregate identity")
        raw={r:{col:float(h.weights(a)@a[col]) for col in ["B_O","B_G","W_O","W_G","T_O","T_G","B_bg","W_bg","T_bg"]} for r,a in g.groupby("region")}
        out[design+"_"+axis]=dict(rows=len(g),means=means,raw_regional=raw,components={k:j.screen(g,g[k].to_numpy(),w,rng) for k in ["delta_B","delta_W","delta_T"]})
    return out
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
        results[tag]=summarize(calculate(cell,old,names,M,shape,scale,tag));R["results"]=results;save()
    screens={}
    for axis in AXES:
        primary=results["full10"]["cell_"+axis]["components"]
        screens[axis]={}
        for k in ["delta_B","delta_W","delta_T"]:
            screens[axis][k]={label:bool(primary[k][label] and all(s*a["components"][k]["mean"]>0 for b in results.values() for key,a in b.items() if key.endswith("_"+axis))) for s,label in [(1,"positive"),(-1,"negative")]}
    R["screens"]=screens
    R["joint_compensation"]=all(a["delta_B"]["negative"] and a["delta_W"]["positive"] and a["delta_T"]["positive"] for a in screens.values())
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
