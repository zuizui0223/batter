"""V78 — replay original WorldClim means and add within-cell climate moments."""
import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio,requests
from pyproj import Transformer
import macro_fd_v77_climate_structural_breadth as a
j=a.j;h=a.h;v=a.v;ck=h.ck;sha=h.sha;v5=v.v5
OUT=Path("v78_fine_climate_breadth");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"e94743c6296faf2a8882680fc415a9f0cfa17ca5"}
BIO=[1,4,5,6,12,15];CLIM=["bio"+str(i) for i in BIO]
FIELDS=[f"{k}_{m}" for m in ["B","W","T"] for k in CLIM+["thermal","precip","climate"]]+["C_coarse","climate_T_minus_coarse","precip_T_minus_thermal_T","F_E","F_V","F_E_minus_climate_T","F_V_minus_climate_T"]
PIN="00513224583665ec0f2f955a4ec252730c4deb2004cce9e793492a3f26df4dcf"
MEMBERS=[
"f61633ffac9d44ed220442b3f7171a06f931726668bfbe9d07d53700b257d8cf",
"a1bacac2f3d645284ee506fdde14226d7c2cafd5997a2af2f802f45e3550ae19",
"32e02d85868734c32547da70cf9c620f4739a3cf5dbc4f2b751e16ebb2338ae1",
"7cc728620cba21564bbed19d5fe6268a0ef0bd2578b757a3acf45ef65b8b4007",
"1e823e951ace0186c6eadd7368b4d0385c8f51cc952282c0f2d640bf7790fea5",
"6e16bf2e37752932cdeb2b209d1e06ba1a154ac012c372e56bc98e774cdfa6c6"]
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V78_STAGE",R["status"],flush=True)
def toy():
    a.toy()
    x=np.array([[1.,2.],[3.,4.]])
    val,frac=v5.aggregate([x,x*x],np.array([[True,False],[True,True]]),[0,1,2],[0,1,2],[0,2],[0,2])
    ck(abs(frac.item()-.75)<1e-12,"toy area support")
    mu=8/3;var=26/3-mu*mu
    ck(abs(val[0,0,0]-mu)<1e-12 and abs(val[0,0,1]-val[0,0,0]**2-var)<1e-12,"toy area moments")
def climate(tx,ty):
    p=Path("wc_bio10m.zip")
    rec=v5.download(requests,"https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip",p,100*1024**2)
    ck(rec["sha256"]==PIN,"climate archive")
    arrays=[];ref=None;rec["members"]={}
    with zipfile.ZipFile(p) as z:
        ck(z.testzip() is None and sum(x.file_size for x in z.infolist())<400*1024**2,"climate archive integrity")
        for i,hsh in zip(BIO,MEMBERS):
            name=f"wc2.1_10m_bio_{i}.tif";files=[f for f in z.infolist() if Path(f.filename).name==name]
            ck(len(files)==1,"climate member");raw=z.read(files[0]);ck(sha(raw)==hsh,"climate TIFF hash");rec["members"][name]=hsh
            with rasterio.MemoryFile(raw) as mf:
                with mf.open() as s:
                    ck(s.count==1 and s.crs.to_epsg()==4326 and s.shape==(1080,2160) and abs(s.transform.a-1/6)<1e-8 and abs(s.transform.e+1/6)<1e-8 and s.scales[0]==1 and s.offsets[0]==0,"climate grid")
                    grid=(s.shape,s.transform,s.crs)
                    if ref is None:ref=grid
                    ck(grid==ref,"common climate grid")
                    arrays.append(s.read(1,masked=True).astype(float).filled(np.nan))
    sx,sy=v5.edges(ref[1],ref[0]);pj=Transformer.from_crs(4326,6933,always_xy=True)
    sx=np.asarray(pj.transform(sx,np.zeros_like(sx))[0]);sy=np.asarray(pj.transform(np.zeros_like(sy),sy)[1])
    valid=np.isfinite(arrays).all(0)
    valid&=(arrays[0]>=-70)&(arrays[0]<=65)&(arrays[1]>=0)&(arrays[2]>=-70)&(arrays[2]<=80)&(arrays[3]>=-100)&(arrays[3]<=65)&(arrays[4]>=0)&(arrays[5]>=0)
    valid&=arrays[2]>=arrays[3]
    ck(valid.sum()==808053,"original climate mask")
    values,frac=v5.aggregate(arrays+[x*x for x in arrays],valid,sx,sy,tx,ty)
    means=values[:,:,:6];second=values[:,:,6:];var=second-means**2
    tol=np.maximum(1e-7,1e-12*np.abs(second))
    ok=np.isfinite(var);ck(np.all(var[ok]>=-tol[ok]),"variance roundoff")
    rec.update(native_shape=list(ref[0]),common_valid_pixels=int(valid.sum()),range_cells_ge50pct=int((frac>=.5).sum()),negative_roundoff_count=int((var[ok]<0).sum()),min_variance=float(var[ok].min()))
    ck(rec["range_cells_ge50pct"]==15070,"climate support")
    R["climate"]=rec;p.unlink()
    return means.reshape(-1,6),np.maximum(var,0).reshape(-1,6),frac.ravel()
def prepare(cells,means,var,area,shape,tag):
    ids=np.ravel_multi_index(cells[["row","col"]].to_numpy(int).T,shape)
    m=means[ids];L=var[ids];s=area[ids];prev=cells[CLIM].to_numpy()
    e=max(float(np.max(abs(m-prev)/(1+abs(prev)))),float(np.max(abs(s-cells.climate_area.to_numpy()))))
    ck(e<1e-10 and np.isfinite(L).all() and (s>=.5-1e-12).all(),"archived climate replay/support")
    R.setdefault("climate_replay",{})[tag]=e
    for k,x in enumerate(CLIM):cells["local_"+x]=L[:,k]
    cells.to_csv(OUT/f"{tag}_cell_climate.csv",index=False)
    return cells
def calculate(cell,old,prior,names,M,shape,tag):
    rows=[];errors=[];ds=list(v.DESIGNS);idx={n:i for i,n in enumerate(names)}
    pr=prior.set_index(["region","species","design"],verify_integrity=True)
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int);ids=np.ravel_multi_index(rc.T,shape);geo=h.build_geometry(rc)
        mu=c[CLIM].to_numpy();L=c[["local_"+k for k in CLIM]].to_numpy()
        m=c.lower_PAVD_fraction.to_numpy();D=m*(1-m);F=D*c.eta.to_numpy();replay=np.c_[D,F]
        ck(np.isfinite(np.c_[mu,L,replay]).all() and (L>=0).all() and (D>0).all() and (F>=0).all() and (F<=D+1e-10).all(),"finite moments")
        p=np.stack([v.v66.weights(rc,d) for d in ds],axis=1)
        bg=p.T@(mu**2)-(p.T@mu)**2;wbg=p.T@L;tbg=bg+wbg
        ck((bg>0).all() and (wbg>0).all(),"positive background")
        oo=old[(old.region==region)&(old.reference=="outside")]
        for species,sub in oo.groupby("species"):
            ix=np.flatnonzero(M[idx[species],ids]);ck(len(ix)==sub.supported_cells.iloc[0],"footprint")
            q=np.stack([v.v66.weights(rc[ix],d) for d in ds],axis=1)
            O,G,mass=a.calc(rc,mu,L,replay,ix,p,q,geo)
            for _,o0 in sub.iterrows():
                k=ds.index(o0.design);o,g=O[k],G[k];pv=pr.loc[(region,species,o0.design)]
                eta=o[13]/o[12]-g[13]/g[12]
                error=max(abs(eta-o0.eta_delta),abs(eta-pv.eta_delta),abs(mass[k]-o0.mass),abs(mass[k]-pv.mass))
                ck(error<1e-10 and mass[k]>=.95-1e-12,"outside reference replay");errors.append(float(error))
                B=(o[:6]-g[:6])/tbg[k];W=(o[6:12]-g[6:12])/tbg[k];T=((o[:6]+o[6:12])-(g[:6]+g[6:12]))/tbg[k]
                ck(np.max(abs(T-B-W))<1e-12,"component identity")
                coarse=(o[:6]-g[:6])/bg[k];coarse_C=(coarse[:4].mean()+coarse[4:].mean())/2
                ck(abs(coarse_C-pv.C)<1e-10,"coarse index replay")
                r=dict(region=region,species=species,family=o0.family,genus=o0.genus,design=o0.design,mass=mass[k],eta_delta=eta,C_coarse=coarse_C,F_E=pv.F_E,F_V=pv.F_V)
                for z,name in enumerate(CLIM):
                    vals={"_O":o[z],"_G":g[z],"_bg":bg[k,z]}
                    err=max(abs(x-pv[name+s])/(1+abs(pv[name+s])) for s,x in vals.items())
                    ck(err<1e-10 and abs(coarse[z]-pv[name])<1e-10,"V77 coarse raw replay");errors.append(float(err))
                    r.update({f"{name}_B_O":o[z],f"{name}_B_G":g[z],f"{name}_B_bg":bg[k,z],f"{name}_W_O":o[6+z],f"{name}_W_G":g[6+z],f"{name}_W_bg":wbg[k,z],f"{name}_T_bg":tbg[k,z]})
                for key,vals in [("B",B),("W",W),("T",T)]:
                    r.update({f"{name}_{key}":val for name,val in zip(CLIM,vals)})
                    th=vals[:4].mean();prc=vals[4:].mean()
                    r.update({f"thermal_{key}":th,f"precip_{key}":prc,f"climate_{key}":(th+prc)/2})
                r.update(climate_T_minus_coarse=r["climate_T"]-coarse_C,precip_T_minus_thermal_T=r["precip_T"]-r["thermal_T"],F_E_minus_climate_T=pv.F_E-r["climate_T"],F_V_minus_climate_T=pv.F_V-r["climate_T"])
                rows.append(r)
        print("V78_REGION",tag,region,len(oo),flush=True)
    d=pd.DataFrame(rows);ck(len(d)==463 and not d.duplicated(["region","species","design"]).any(),"roster")
    R.setdefault("pair_replay",{})[tag]=max(errors);d.to_csv(OUT/f"{tag}_fine_climate.csv",index=False);return d
def summarize(d):
    rng=np.random.default_rng(20261202);out={}
    rawcols=[f"{k}_{s}" for k in CLIM for s in ["B_O","B_G","B_bg","W_O","W_G","W_bg","T_bg"]]
    for design,g in d.groupby("design"):
        w=h.weights(g);raw={r:{k:float(h.weights(s)@s[k]) for k in rawcols} for r,s in g.groupby("region")}
        out[design]=dict(rows=len(g),means={k:float(w@g[k]) for k in FIELDS},raw_regional=raw,screens={k:j.screen(g,g[k].to_numpy(),w,rng) for k in FIELDS})
        for k in CLIM+["thermal","precip","climate"]:ck(abs(out[design]["means"][k+"_T"]-out[design]["means"][k+"_B"]-out[design]["means"][k+"_W"])<1e-12,"aggregate component identity")
    return out
def main():
    toy();raw=Path("v73a.zip").read_bytes();ck(sha(raw)=="f77aa690ce5beccc92f7b57725ddc75abd9eb2f63f582630aed4e00fda875775","V73A archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"CRC");full=h.read(z,"full_cell_terrain.csv","29c348caf09d6e92ca942cbcee39427685fc635435ae4a2713b331f1cac69a17");fr=h.read(z,"full_range_terrain.csv","7ff7aca13c0fdf8ef1949b87ec50358376497c0fb97be5f074606e05ac3a6fcc")
        common=h.read(z,"common_cell_terrain.csv","f47d678833994466993b83415b0dd4d702ef14857d1d42b4a4912c0a2baea1f3");cr=h.read(z,"common_range_terrain.csv","3c04b50d32a97eb171da6ee685573385ac8dd03bfc5b89889dbe124d1cea99ad")
    raw=Path("v77.zip").read_bytes();ck(sha(raw)=="fb61f11e37d7241cb419edf42038862aaebd16b4abc33b18b274fa1a00dae1fe","V77 archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"CRC V77");prior={tag:h.read(z,tag+"_climate_structural.csv",digest) for tag,digest in [("full10","81fc2672fc56872b17cc4a9b1f2cb43b888641dc16ca06fb7376c76f457b7919"),("common5","a4a811ca88bb2a23f42221afa0800793998bd9a58af46c3bd371f2b3ae3884bc"),("common10","0351d48f2709dfb4423b6a42eba78d954c0bcf89b6e6bcb28e655d93238958a9")]}
    ck(len(full)==2487 and len(common)==2477 and len(fr)==len(cr)==940 and all(len(x)==463 for x in prior.values()),"frame")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"maps");ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","metadata");ck(crs.to_epsg()==6933,"grid CRS")
    tx,ty=v5.edges(T,shape)
    R["status"]="CLIMATE";save();means,var,area=climate(tx,ty)
    full=prepare(full,means,var,area,shape,"full");common=prepare(common,means,var,area,shape,"common")
    R["status"]="MOMENTS";save();results={}
    for tag,cell,old in [("full10",full,fr),("common5",common,cr),("common10",common,cr)]:
        results[tag]=summarize(calculate(cell,old,prior[tag],names,M,shape,tag));R["results"]=results;save()
    primary=results["full10"]["cell"]["screens"]
    R["screens"]={k:{label:bool(primary[k][label] and all(s*a["means"][k]>0 for f in results.values() for a in f.values())) for s,label in [(1,"positive"),(-1,"negative")]} for k in FIELDS}
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
