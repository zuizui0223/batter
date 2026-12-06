"""B58A: verify area-weighted overlay on fixed real MODIS tile h12v09.
Only environmental data are opened. No bat response or association scoring.
"""
import io, hashlib, json, re, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import CRS, Transformer
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from pyhdf.SD import SD,SDC

ROOT,OUT=map(Path,sys.argv[1:3]); OUT.mkdir(parents=True,exist_ok=True)
RADIUS=6371007.181
SIN=CRS.from_proj4(f"+proj=sinu +R={RADIUS} +units=m +no_defs +type=crs")
TO=Transformer.from_crs(SIN,6933,always_xy=True,force_over=True)
BACK=Transformer.from_crs(6933,SIN,always_xy=True,force_over=True)
def require(ok,m):
    if not bool(ok): raise ValueError(m)
def sha(b): return hashlib.sha256(b).hexdigest()
def archive(p,pin,names):
    b=p.read_bytes();require(sha(b)==pin,p.name+" outer hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        require(z.testzip() is None,p.name+" CRC")
        out={}
        for name in names:
            hit=[n for n in z.namelist() if n.endswith(name)]
            require(len(hit)==1,"unique "+name)
            out[name]=z.read(hit[0])
        return out
def hdf(p,fields):
    f=SD(str(p),SDC.READ); s=f.attributes()["StructMetadata.0"]
    require("GCTP_SNSOID" in s and str(RADIUS) in s,"MODIS sinusoidal sphere")
    def pair(name):
        m=re.search(name+r"\s*=\s*\(\s*([-+.0-9Ee]+)\s*,\s*([-+.0-9Ee]+)\s*\)",s)
        require(m is not None,"tile metadata "+name)
        return tuple(map(float,m.groups()))
    x0,y1=pair("UpperLeftPointMtrs");x1,y0=pair("LowerRightMtrs")
    require(abs((x1-x0)/2400-463.312716525)<1e-5 and abs((y1-y0)/2400-463.312716525)<1e-5,"native pixel size")
    a={};att={}
    for n in fields:
        d=f.select(n); a[n]=d.get();att[n]=d.attributes();d.endaccess()
        require(a[n].shape==(2400,2400),"SDS shape "+n)
    f.end()
    return (x0,y0,x1,y1),a,att
def weights(tile,rect,order=8,n=2400):
    """Target-projection areas per intersecting source pixel (m²).
    Horizontal row strips are integrated over target y, not native raster centres.
    """
    x0,y0,x1,y1=tile;L,B,R,T=rect
    dy=(y1-y0)/n;dx=(x1-x0)/n
    yy=np.linspace(y1,y0,n+1)
    yt=TO.transform(np.zeros(n+1),yy)[1]
    require(np.isfinite(yt).all() and (np.diff(yt)<0).all(),"monotone target row boundaries")
    rows=np.flatnonzero((yt[:-1]>B)&(yt[1:]<T))
    if not len(rows):return None
    hi=np.minimum(yt[rows],T);lo=np.maximum(yt[rows+1],B)
    g,w=leggauss(order)
    # Clipping at pixel edges creates kinks. Composite quadrature preserves the
    # same area estimand; eight equal subintervals per source row passed the
    # original 20 synthetic cases locally with unchanged tolerances.
    sub=8
    g=((np.arange(sub)[:,None]+(g[None,:]+1)/2)/sub).ravel()*2-1
    w=np.tile(w/sub,sub)
    cy=(hi+lo)[:,None]/2+(hi-lo)[:,None]/2*g[None,:]
    # Transform both target meridians back to the source x grid at each quadrature y.
    xleft=BACK.transform(np.full(cy.shape,L),cy)[0]
    xright=BACK.transform(np.full(cy.shape,R),cy)[0]
    require(np.isfinite(xleft).all() and np.isfinite(xright).all() and (xright>xleft).all(),"inverse x bounds")
    c0=max(0,int(np.floor((xleft.min()-x0)/dx)))
    c1=min(n,int(np.ceil((xright.max()-x0)/dx)))
    if c0>=c1:return None
    cols=np.arange(c0,c1); px0=x0+cols*dx;px1=px0+dx
    a=np.zeros((len(rows),len(cols)),dtype=float)
    for k in range(len(g)):
        sl=xleft[:,k,None];sr=xright[:,k,None]
        ol=np.maximum(0,np.minimum(sr,px1[None,:])-np.maximum(sl,px0[None,:]))
        scale=(R-L)/(sr-sl)
        a+=ol*scale*((hi-lo)*w[k]/2)[:,None]
    require(np.isfinite(a).all() and (a>=0).all(),"nonnegative area")
    if a.sum()==0:return None
    return rows,cols,a
def intersection_area(tile,rect):
    """Independent adaptive integral of the entire tile width intersecting the parent."""
    x0,y0,x1,y1=tile;L,B,R,T=rect
    by=TO.transform(0.,y0)[1];ty=TO.transform(0.,y1)[1]
    b=max(B,by);t=min(T,ty)
    if b>=t:return 0.
    def width(y):
        l=BACK.transform(L,y)[0];r=BACK.transform(R,y)[0]
        require(r>l,"reference inverse width")
        return max(0.,min(x1,r)-max(x0,l))*(R-L)/(r-l)
    return quad(width,b,t,epsabs=1.,epsrel=1e-10,limit=200)[0]
def check_geometry(tile,rect):
    p=weights(tile,rect,8);q=weights(tile,rect,16)
    ref=intersection_area(tile,rect); area=(rect[2]-rect[0])*(rect[3]-rect[1])
    if p is None or q is None:
        require(p is None and q is None and ref/area<1e-8,"zero overlap audit")
        return None
    i,j,a=p; k,l,b=q
    # The coarse quadrature may omit only a boundary column with tiny area.
    ra=np.union1d(i,k); ca=np.union1d(j,l)
    A=np.zeros((len(ra),len(ca))); B=np.zeros_like(A)
    A[np.ix_(np.searchsorted(ra,i),np.searchsorted(ca,j))]=a
    B[np.ix_(np.searchsorted(ra,k),np.searchsorted(ca,l))]=b
    err=abs(a.sum()-ref)/area;conv=np.abs(A-B).sum()/area
    require(err<=1e-6 and conv<=1e-5,f"area/convergence tolerance: area={err:.9g}, pixel={conv:.9g}, tile={tile}, rect={rect}")
    return i,j,a,err,conv
def summarize(lc,npp,ix,jx,w):
    crop=lambda a:a[np.ix_(ix,jx)]
    lw=crop(lc["LW"]); cl=crop(lc["LC_Type1"]); qc=crop(lc["QC"])
    land=lw==2;water=lw==1
    valid=land&(cl>=1)&(cl<=16)&np.isin(qc,[0,5,6,7,8,9])
    strict=land&(cl>=1)&(cl<=16)&(qc==0)
    land_a=float(w[land].sum());water_a=float(w[water].sum())
    z={"overlap_m2":float(w.sum()),"land_m2":land_a,"water_m2":water_a,
       "known_mask_m2":land_a+water_a}
    for key,m in [("lc",valid),("lc_strict",strict)]:
        a=np.bincount(cl[m].astype(int),weights=w[m],minlength=17)[1:17]
        require(abs(a.sum()-w[m].sum())<=1e-6*max(1.,w.sum()),"class-area closure")
        z[key+"_valid_m2"]=float(a.sum())
        z.update({f"{key}_class_{k}_m2":float(a[k-1]) for k in range(1,17)})
    for yr,d in npp.items():
        v=crop(d["Npp_500m"]);q=crop(d["Npp_QC_500m"])
        valid=land&(v>=-30000)&(v<=32700)&(q>=0)&(q<=100)
        for key,m in [("npp",valid),("npp_strict",valid&(q<=50))]:
            z[f"{key}_{yr}_valid_m2"]=float(w[m].sum())
            z[f"{key}_{yr}_weighted_sum"]=float(w[m]@(v[m].astype(float)*.0001))
        z[f"negative_npp_{yr}_area_m2"]=float(w[valid&(v<0)].sum())
    require(z["known_mask_m2"]<=z["overlap_m2"]*(1+1e-10),"mask-area closure")
    return z
def main():
    audit=archive(ROOT/"audit.zip","334c44dfb3d0f0199d8429826347eb33890a30f41dd064f806758ccf755ebe6c",["source_audit.json","environment_parent_pre_modis.csv"])
    src=archive(ROOT/"modis.zip","428f9c4df4cf26f10d4630463c46d4bab3b7cb5c231bb362eb1bf23bc2478298",["modis_source_receipt.json"])
    ar=json.loads(audit["source_audit.json"]);sr=json.loads(src["modis_source_receipt.json"])
    require(sr["status"]=="SAMPLES_VERIFIED" and len(sr["samples"])==4,"verified sample receipt")
    d=pd.read_csv(io.BytesIO(audit["environment_parent_pre_modis.csv"]));d=d[d.pre_modis_support]
    require(len(d)==3825,"exact pre-MODIS roster")
    tr=ar["range_transform"]; dx=abs(tr[0]);dy=abs(tr[4]);parent_area=dx*dy
    geom=None; lc=None; npp={}; sources=[]
    for item in sr["samples"]:
        p=ROOT/item["filename"]; require(sha(p.read_bytes())==item["sha256"],"pinned real sample bytes")
        product=item["product"];year=int(item["year"])
        fields=["LC_Type1","QC","LW"] if product=="MCD12Q1" else ["Npp_500m","Npp_QC_500m"]
        g,a,att=hdf(p,fields)
        if geom is None:geom=g
        require(np.max(abs(np.array(g)-geom))<.001,"cross-product sample geometry")
        if product=="MCD12Q1":lc=a
        else:
            meta=att["Npp_500m"]
            require("scale_factor" in meta and np.isclose(float(meta["scale_factor"]),.0001,rtol=1e-6,atol=0),"NPP scale")
            npp[year]=a
        sources.append({"product":product,"year":year,"sha256":item["sha256"],"attributes":att})
    require(lc is not None and set(npp)=={2019,2020,2021},"complete sample years")
    rows=[];emax=0.;cmax=0.
    # This loops over all 3825 environment-only candidate rectangles. Most reject on y or x.
    for r in d.itertuples():
        rect=(r.x-dx/2,r.y-dy/2,r.x+dx/2,r.y+dy/2)
        # Fast y prefilter; no selection using richness or environment effects.
        if TO.transform(0.,geom[1])[1]>=rect[3] or TO.transform(0.,geom[3])[1]<=rect[1]:continue
        z=check_geometry(geom,rect)
        if z is None:continue
        i,j,w,e,c=z;emax=max(emax,e);cmax=max(cmax,c)
        rows.append({"parent_id":int(r.parent_id),"region":r.region,**summarize(lc,npp,i,j,w)})
    require(len(rows)>0,"pilot intersects eligible parents")
    # Independent synthetic stress tests with high latitude + dateline/tile boundary.
    stress=[]
    for lon,lat in [(-123,49),(142,49),(179,50),(-179,-45),(22,-34)]:
        fx,fy=Transformer.from_crs(4326,6933,always_xy=True).transform(lon,lat)
        rect=(fx-dx/2,fy-dy/2,fx+dx/2,fy+dy/2)
        sx,sy=BACK.transform(fx,fy);side=1111950.519667
        # Four tile placements, including rectangles crossing both boundaries.
        for ox,oy in [(0,0),(-side/2,-side/2),(-side,-side),(-side/2,0)]:
            tile=(sx+ox,sy+oy,sx+ox+side,sy+oy+side)
            z=check_geometry(tile,rect)
            if z is not None:stress.append({"lon":lon,"lat":lat,"area_error":z[3],"pixel_convergence":z[4]})
    require(len(stress)>=10,"stress support")
    out=pd.DataFrame(rows)
    out.to_csv(OUT/"pilot_tile_area_sums.csv",index=False)
    report={"stage":"B58A_MODIS_GEOMETRY_PILOT","effect_scoring":False,"status":"PASS",
        "sample_tile":"h12v09","quadrature_subintervals_per_row":8,"intersecting_parents":len(out),
        "complete_parent_geometry":int((out.overlap_m2/parent_area>=.999999).sum()),
        "max_reference_area_error":emax,"max_pixel_weight_8_16_error":cmax,
        "stress_tests":len(stress),"max_stress_area_error":max(s["area_error"] for s in stress),
        "max_stress_convergence":max(s["pixel_convergence"] for s in stress),
        "tile_bounds":geom,"sources":sources,"notes":"One tile only; no full support freeze and no H1/H2 effects."}
    (OUT/"pilot_receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=str))
    print("B58A_PILOT",json.dumps({k:v for k,v in report.items() if k!="sources"},allow_nan=False),flush=True)
if __name__=="__main__":main()
