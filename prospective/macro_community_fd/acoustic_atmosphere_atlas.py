"""Geographic climate modulation of fixed-budget acoustic propagation, not calibrated reach."""
from pathlib import Path
import io,json,hashlib,zipfile,re
import numpy as np
import pandas as pd
import requests,rasterio
from rasterio.warp import reproject,Resampling
from scipy.special import lambertw
from scipy.optimize import brentq
from pyproj import Transformer
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges,REGIONS
OUT=Path("acoustic_atmosphere_atlas.json")
BASE="https://geodata.ucdavis.edu/climate/worldclim/2_1/base/"
FMIN,FMAX=10.,110.
R0=.1
BUDGETS=(40,60,80)
REFP=101.325
T0=293.15
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("ACOUSTIC_ATLAS_STAGE",o["status"],flush=True)
def es(T):
    return REFP*10**(-6.8346*(273.16/(T+273.15))**1.261+4.6151)
def alpha(f,T,e,p):
    f=np.asarray(f,float)*1000
    T=np.asarray(T,float)+273.15
    q=T/T0
    h=100*np.asarray(e)/p
    fo=p/REFP*(24+40400*h*(.02+h)/(.391+h))
    fn=p/REFP*q**(-.5)*(9+280*h*np.exp(-4.17*(q**(-1/3)-1)))
    a=8.686*f*f*(1.84e-11*(REFP/p)*q**.5+q**(-2.5)*(
        .01275*np.exp(-2239.1/T)*fo/(fo*fo+f*f)+.1068*np.exp(-3352./T)*fn/(fn*fn+f*f)))
    return a
def reach(a,B,k):
    a=np.asarray(a,float);v=a*np.log(10)/20
    rfree=R0*10**(B/(20*k))
    # log(r/r0)+v*(r-r0)=B/k * ln(10)/20
    z=np.where(v>0,v*rfree*np.exp(v*R0),0.)
    r=np.divide(lambertw(z).real,v,out=np.full_like(v,rfree),where=v>0)
    assert np.isfinite(r).all() and np.all(r>=R0-1e-12)
    return r
def selftest():
    f=np.array([10.,30.,50.,100.,110.])
    a=alpha(f,25.,.5*es(25.),REFP)
    assert (np.diff(a)>0).all() and (a>0).all()
    err=0.
    for B in BUDGETS:
        for k in (1,2):
            for aa in np.r_[0.,a]:
                r=float(reach(aa,B,k));z=brentq(lambda x:k*(20*np.log10(x/R0)+aa*(x-R0))-B,R0,1e5)
                err=max(err,abs(r-z))
    assert err<1e-8
    assert np.all(reach(a,60,1)>reach(a,60,2))
    return {"frequency_khz":f.tolist(),"alpha_25C_RH50_dB_m":a.tolist(),
            "oneway_B60_m":reach(a,60,1).tolist(),"roundtrip_B60_m":reach(a,60,2).tolist(),
            "inverse_check_max_m":err,"interpretation":"equation checks; not empirical calibration"}
def download(tag,rec):
    name=f"wc2.1_10m_{tag}.zip"
    url=BASE+name;p=Path(name);h=hashlib.sha256();n=0
    with requests.get(url,stream=True,timeout=(30,90)) as r:
        rec["http"]=r.status_code;r.raise_for_status()
        with p.open("wb") as f:
            for chunk in r.iter_content(1024*1024):
                n+=len(chunk);assert n<=80*1024**2
                h.update(chunk);f.write(chunk)
    rec.update(url=url,bytes=n,sha256=h.hexdigest())
    return p
def load(tag,rec):
    p=download(tag,rec);out=[];grid=None
    with zipfile.ZipFile(p) as z:
        expected=1 if tag=="elev" else 12
        hits={}
        for m in z.infolist():
            fn=Path(m.filename).name
            if tag=="elev":
                if fn=="wc2.1_10m_elev.tif":hits[1]=m
            else:
                mat=re.fullmatch(r"wc2\.1_10m_"+tag+r"_(\d{2})\.tif",fn)
                if mat:
                    k=int(mat.group(1));assert k not in hits;hits[k]=m
        assert set(hits)==set(range(1,expected+1)),(tag,list(hits))
        assert sum(v.file_size for v in hits.values())<150*1024**2
        rec["members"]={}
        for k in sorted(hits):
            b=z.read(hits[k]);rec["members"][str(k)]={"file":hits[k].filename,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
            with rasterio.MemoryFile(b) as mem,mem.open() as d:
                assert d.count==1 and d.crs is not None
                g=(d.shape,d.transform,d.crs)
                if grid is None:grid=g
                assert g==grid
                a=d.read(1,masked=True).astype("float64").filled(np.nan)
                assert np.isfinite(a).any()
                out.append(a)
    p.unlink()
    rec["grid"]={"shape":list(grid[0]),"transform":list(grid[1]),"crs":str(grid[2])}
    return np.array(out),grid
def warp(a,grid,shape,T,crs,srcnodata=np.nan):
    out=np.full(shape,np.nan,np.float64)
    reproject(a,out,src_transform=grid[1],src_crs=grid[2],src_nodata=srcnodata,
              dst_transform=T,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.average,num_threads=2)
    return out.ravel()
def climates(o,shape,T,crs):
    o["climate_sources"]={}
    arrays={};grid=None
    for tag in ("tavg","vapr","elev"):
        rec={};o["climate_sources"][tag]=rec
        a,g=load(tag,rec)
        if grid is None:grid=g
        assert g==grid,"source grids differ"
        arrays[tag]=a
        o["status"]="CLIMATE_"+tag;save(o)
    temp=arrays["tavg"];vap=arrays["vapr"];elev=arrays["elev"][0]
    assert -100<np.nanmin(temp)<0 and 0<np.nanmax(temp)<80
    assert 0<=np.nanmin(vap) and np.nanmax(vap)<15
    assert -1000<np.nanmin(elev) and np.nanmax(elev)<10000
    res=[];months=[]
    for m in range(12):
        good=np.isfinite(temp[m])&np.isfinite(vap[m])&np.isfinite(elev)
        cover=warp(good.astype(float),grid,shape,T,crs,srcnodata=None)
        t,e,z=[warp(np.where(good,a,np.nan),grid,shape,T,crs) for a in (temp[m],vap[m],elev)]
        p=REFP*np.maximum(0,1-2.25577e-5*z)**5.25588
        with np.errstate(invalid="ignore",divide="ignore"):
            h=100*e/p
            ok=(cover>=.5)&np.isfinite(t)&np.isfinite(e)&np.isfinite(p)&(t>=-20)&(t<=50)&(p>=60)&(p<=110)&(e>=0)&(e<=es(t))&(h>=.01)&(h<=5)
            hs=100*e/REFP
            ok&=(hs>=.01)&(hs<=5)
        res.append((t,e,p,ok))
        months.append({"month":m+1,"coverage_ge50":int((cover>=.5).sum()),"admitted":int(ok.sum())})
    o["monthly_support"]=months
    t,e,p,ok=[np.stack([r[i] for r in res]) for i in range(4)]
    ok=ok.astype(bool);cell=ok.sum(0)>=6;ok&=cell[None,:]
    assert cell.any()
    return t,e,p,ok,cell
def quant(x):
    x=np.asarray(x,float)
    x=x[np.isfinite(x)]
    if not len(x):return None
    return {"n":len(x),"mean":float(x.mean()),"q05_q25_median_q75_q95":[float(y) for y in np.quantile(x,[.05,.25,.5,.75,.95])]}
def cell_mean(v,ok):
    n=ok.sum(0)
    return np.divide(np.where(ok,v,0).sum(0),n,out=np.zeros(n.shape,float),where=n>0)
def stat(v,ok,ref):
    mu=cell_mean(v,ok);cells=ok.any(0)
    assert cells.all()
    vv=cell_mean((v-mu[None,:])**2,ok)
    # law of total variance, equal geographic cell then equal valid month
    total=float(np.mean(vv)+np.var(mu))
    return {"log_ratio_mean":float(mu.mean()-ref),"geometric_mean_m":float(np.exp(mu.mean())),
            "geo_log_sd":float(mu.std()),"seasonal_log_rms_sd":float(np.sqrt(vv.mean())),
            "total_log_sd":float(np.sqrt(total)),"cell_annual_log_ratio":quant(mu-ref),
            "conditional_months_per_cell":quant(ok.sum(0))}
def main():
    o={"status":"START","stage":"fixed budget atmospheric acoustic propagation atlas",
       "limits":["physical scenario, not ecology or calibration","monthly 1970–2000 gridded climate not bat activity","fixed budget, source level, target strength and detector response unknown","no vegetation, beam or vertical climate gradient","no causal inference"]}
    try:
        o["equation_check"]=selftest()
        a=source(o);names,X,shape,crs,T=read_ranges(o)
        roster=sorted(set(names)&set(a.index));assert len(roster)==301
        a=a.loc[roster].copy();f=pd.to_numeric(a.PF,errors="coerce")
        use=f.between(FMIN,FMAX)
        o["frequency_roster"]={"range_matched":len(roster),"admitted":int(use.sum()),"excluded":int((~use).sum()),"PF_range_kHz":[float(f.min()),float(f.max())]}
        a=a.loc[use];f=f.loc[use];ix={n:i for i,n in enumerate(names)}
        o["status"]="ROSTER";save(o)
        temp,vap,p,ok,cell=climates(o,shape,T,crs)
        o["climate_cells"]=int(cell.sum())
        full=X.sum(0);N=X.shape[1];S=np.zeros(N);S2=np.zeros(N);Q=np.zeros(N);Q2=np.zeros(N)
        S_echo=np.zeros(N);S_echo2=np.zeros(N);Q_echo=np.zeros(N);Q_echo2=np.zeros(N);count=np.zeros(N,np.int32)
        o["species"]={};rejected={};rankchecks=0
        for n in sorted(a.index):
            idx=ix[n];fr=float(f.loc[n]);rng=X[idx];ids=np.flatnonzero(rng&cell)
            if len(ids)<10 or len(ids)/rng.sum()<.5:
                rejected[n]={"range_cells":int(rng.sum()),"supported_cells":len(ids)};continue
            m=ok[:,ids];tt=np.where(m,temp[:,ids],20.);ee=np.where(m,vap[:,ids],.5*es(20.));pp=np.where(m,p[:,ids],REFP)
            aa=alpha(fr,tt,ee,pp);ar=float(alpha(fr,20.,.5*es(20.),REFP));asea=alpha(fr,tt,ee,REFP)
            assert np.isfinite(aa).all() and (aa>0).all()
            # Analytical monotonicity checked on each admitted climate for this frequency.
            assert np.all(alpha(fr+.01,tt,ee,pp)>aa);rankchecks+=int(m.sum())
            record={"PF_kHz":fr,"range_cells":int(rng.sum()),"supported_cells":len(ids),"coverage":len(ids)/int(rng.sum()),"scenarios":{}}
            for B in BUDGETS:
                for k in (1,2):
                    rr=np.log(reach(aa,B,k));ref=float(np.log(reach(ar,B,k)))
                    st=stat(rr,m,ref);st["reference_m"]=float(np.exp(ref))
                    if B==60:
                        sea=np.log(reach(asea,B,k))
                        st["sea_level_pressure_log_ratio_mean"]=float(cell_mean(sea,m).mean()-ref)
                        u=cell_mean(rr,m)
                        if k==1:
                            S[ids]+=u;S2[ids]+=u*u;Q[ids]+=ref;Q2[ids]+=ref*ref
                        else:
                            S_echo[ids]+=u;S_echo2[ids]+=u*u;Q_echo[ids]+=ref;Q_echo2[ids]+=ref*ref
                    record["scenarios"][f"B{B}_path{k}"]=st
            count[ids]+=1;o["species"][n]=record
        o["excluded_species_support"]=rejected;o["frequency_monotonicity_checks"]=rankchecks
        assert len(o["species"])>=30
        o["species_summary"]={}
        for B in BUDGETS:
            for k in (1,2):
                key=f"B{B}_path{k}";q=[z["scenarios"][key] for z in o["species"].values()]
                o["species_summary"][key]={v:quant([x[v] for x in q]) for v in ("log_ratio_mean","geometric_mean_m","reference_m","geo_log_sd","seasonal_log_rms_sd","total_log_sd")}
        o["status"]="SPECIES_COMPLETE";save(o)
        cov=np.divide(count,full,out=np.zeros(N,float),where=full>0)
        admitted=cell&(count>=5)&(cov>=.2);assert admitted.any()
        def aggregate(S,S2,Q,Q2):
            n=np.maximum(count,1)
            m=S/n;ref=Q/n
            var=np.maximum(0,S2/n-m*m);rv=np.maximum(0,Q2/n-ref*ref)
            ratio=np.divide(var,rv,out=np.full(N,np.nan),where=rv>1e-12)
            return m,ref,var,rv,ratio
        m1,r1,v1,rv1,rat1=aggregate(S,S2,Q,Q2)
        m2,r2,v2,rv2,rat2=aggregate(S_echo,S_echo2,Q_echo,Q_echo2)
        rc=np.array(np.unravel_index(np.arange(N),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        masks={"all":admitted}
        for tag,(l,h,b,t) in REGIONS.items():masks[tag]=admitted&(lon>=l)&(lon<=h)&(lat>=b)&(lat<t)
        o["map_summary"]={}
        for tag,q in masks.items():
            o["map_summary"][tag]={"cells":int(q.sum()),"coverage":quant(cov[q]),"oneway_m":quant(np.exp(m1[q])),"roundtrip_m":quant(np.exp(m2[q])),
                "oneway_log_ratio":quant((m1-r1)[q]),"roundtrip_log_ratio":quant((m2-r2)[q]),
                "oneway_log_variance_ratio":quant(rat1[q]),"roundtrip_log_variance_ratio":quant(rat2[q])}
        bands={"mapped_richness":full.astype(float),"admitted_frequency_richness":count.astype(float),"trait_coverage":cov,
               "oneway_B60_geometric_mean_m":np.exp(m1),"roundtrip_B60_geometric_mean_m":np.exp(m2),
               "oneway_log_ratio_fixed_climate":m1-r1,"roundtrip_log_ratio_fixed_climate":m2-r2,
               "oneway_log_variance_ratio":rat1,"roundtrip_log_variance_ratio":rat2}
        path=Path("acoustic_atmosphere_atlas_96km.tif")
        with rasterio.open(path,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",
                           crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            for i,(name,x) in enumerate(bands.items(),1):
                z=np.where(admitted&np.isfinite(x),x,-9999).astype("float32").reshape(shape)
                ds.write(z,i);ds.set_band_description(i,name)
        with rasterio.open(path) as ds:
            assert ds.count==len(bands) and ds.shape==shape and ds.crs==crs
            for i,(name,x) in enumerate(bands.items(),1):
                valid=admitted&np.isfinite(x)
                z=ds.read(i).ravel()
                assert np.array_equal(z[valid],x[valid].astype("float32")) and (z[~valid]==-9999).all()
        o["map"]={"bands":list(bands),"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"bytes":path.stat().st_size}
        o["status"]="COMPLETE_PHYSICAL_SCENARIO";save(o)
        print("ACOUSTIC_ATLAS_SUMMARY",json.dumps({k:o[k] for k in ("equation_check","frequency_roster","monthly_support","climate_cells","species_summary","map_summary","map")},allow_nan=False),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:200];save(o);raise
if __name__=="__main__":main()
