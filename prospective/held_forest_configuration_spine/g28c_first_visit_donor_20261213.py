"""G28c: exact first-visit matching; distinct measured endpoint from occupancy model."""
from pathlib import Path
import sys,hashlib,io,json,zipfile
import numpy as np,pandas as pd
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
assert hashlib.sha256(SRC.read_bytes()).hexdigest()=="872adc6359899fb17afa2e7f92d42e8c774efba8329d5f0cd0d88c8be400b9d6"
pins={"detections.csv":"fad89a5353b344bc1cc573938cc4166f7d61168182adeaee7e4199c07da4fecc","site_covariates.csv":"fb46e26d652d3eb85253908ad9126a019ba4439ebd4fc373ec5fc55054b983a5","distance.csv":"a72b671f60eb027c7efdfa036a284fbc94c9127ccad9451d15f2c1a8f66e9e51","visits.csv":"c6962e7a353a49516a7292b4a07e1a9c1223a8a139d83d40da5c61e8ec70cca9"}
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None
    files={}
    for k,h in pins.items():
        ns=[n for n in z.namelist() if Path(n).name==k];assert len(ns)==1
        b=z.read(ns[0]);assert hashlib.sha256(b).hexdigest()==h;files[k]=b
d=pd.read_csv(io.BytesIO(files["detections.csv"]));c=pd.read_csv(io.BytesIO(files["site_covariates.csv"])).sort_values("si")
D=pd.read_csv(io.BytesIO(files["distance.csv"]),index_col=0)
v=pd.read_csv(io.BytesIO(files["visits.csv"]))
assert len(d)==7770 and d.y.sum()==1710 and d.y.isin([0,1]).all()
assert not d.duplicated(["si","yi","ri","ti"]).any()
assert len(c)==18 and c.si.tolist()==list(range(1,19))
sites=c.site.to_list();assert D.index.to_list()==D.columns.to_list()==sites
D=D.to_numpy(float);assert np.allclose(D,D.T)
cov=c.cover_1.to_numpy(float);C=abs(cov[:,None]-cov[None,:])
Y=np.zeros((18,5,3,42),float);Y[d.si.to_numpy(int)-1,d.yi.to_numpy(int)-1,d.ri.to_numpy(int)-1,d.ti.to_numpy(int)-1]=d.y
n=np.zeros((18,5),int);n[v.si.to_numpy(int)-1,v.yi.to_numpy(int)-1]=v.nrep
mask=np.arange(3)[None,None,:]<n[:,:,None];assert n.sum()==185 and n.min()>=1 and n.max()<=3 and Y[mask].sum()==1710
assert d.groupby(["si","yi","ri"]).size().eq(42).all()
checks=0;maxerr=0.
def eq(a,b,tol=1e-10):
    global checks,maxerr
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape
    e=float(np.max(abs(a-b),initial=0));checks+=a.size;maxerr=max(maxerr,e);assert e<tol
def norm(x):
    z=x/x.sum();eq(z.sum(),1.);return z
def score(y,p):
    n=y.sum(1);pos=n>0;w=p/p.sum()
    ce=tv=None
    if pos.any():
        obs=y[pos]/n[pos,None];ce=float(np.mean(-obs@np.log(w)));tv=float(np.mean(.5*abs(obs-w).sum(1)))
    return {"binary":float(np.mean(-y*np.log(p)-(1-y)*np.log1p(-p))),"brier":float(np.mean((y-p)**2)),
          "richness":float(np.mean(abs(n-p.sum()))),"comp":ce,"TV":tv}
def avg(x):return float(np.mean(x)) if len(x) else None
def run(scale,a,allvisit):
    rows=[]
    P=Y.sum(2)/n[:,:,None] if allvisit else Y[:,:,0,:]
    for s in range(18):
        other=np.flatnonzero(np.arange(18)!=s)
        dc=C[np.ix_(other,other)];dd=D[np.ix_(other,other)]
        sc=np.median(dc[dc>0])*scale;sd=np.median(dd[dd>0])*scale
        cw=np.exp(-C[s,other]/sc);dw=np.exp(-D[s,other]/sd)
        for j in range(5):
            tr=np.flatnonzero(np.arange(5)!=j)
            p=(P[:,tr].sum(1)+a)/(4+2*a);assert (p>0).all() and (p<1).all()
            models={"U":p[other].mean(0),"C":norm(cw)@p[other],"G":norm(dw)@p[other],"CG":norm(cw*dw)@p[other],"L":p[s]}
            y=Y[s,j,:n[s,j],:] if allvisit else Y[s,j,:1,:]
            rows.append({"site":sites[s],"year":2009+j,"scores":{k:score(y,v) for k,v in models.items()}})
    def agg(rs,k,m):
        vs=[]
        for s in sorted(set(r["site"] for r in rs)):
            vals=[r["scores"][k][m] for r in rs if r["site"]==s and r["scores"][k][m] is not None]
            if vals:vs.append(avg(vals))
        return avg(vs)
    keys=["binary","brier","richness","comp","TV"];models=["U","C","G","CG","L"]
    result={"scores":{k:{m:agg(rows,k,m) for m in keys} for k in models},"comparisons":{},"rows":rows}
    for b,k in [("U","C"),("G","CG"),("U","G"),("U","L"),("CG","L")]:
        rr={}
        for m in keys:
            def gain(x):
                z=[r for r in x if r["scores"][b][m] is not None and r["scores"][k][m] is not None]
                return agg(z,b,m)-agg(z,k,m) if z else None
            v1=[gain([r for r in rows if r["site"]==s]) for s in sites]
            d1=[gain([r for r in rows if r["site"]!=s]) for s in sites]
            d2=[gain([r for r in rows if r["year"]!=y]) for y in range(2009,2014)]
            rr[m]={"gain":gain(rows),"wins":sum(x is not None and x>1e-12 for x in v1),"site_delete_range":[min(d1),max(d1)],"year_delete_range":[min(d2),max(d2)]}
        result["comparisons"][b+"_"+k]=rr
    return result
res={"source":{"sites":18,"site_years":90,"taxa":42,"first_visit_detections":int(Y[:,:,0,:].sum()),"first_visit_zero":int((Y[:,:,0,:].sum(2)==0).sum()),"valid_visits":185,"all_zero_valid_visits":int((Y[mask].sum(1)==0).sum())},"arms":{}}
for k,sc,a,allv in [("main",1,.5,False),("scalehalf",.5,.5,False),("scaledouble",2,.5,False),("beta025",1,.25,False),("beta1",1,1,False),("allvisit",1,.5,True)]:
    res["arms"][k]=run(sc,a,allv)
res["audit"]={"checks":checks,"max_error":maxerr}
(OUT/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("G28C_SOURCE="+json.dumps({"source":res["source"],"audit":res["audit"],"hash":hashlib.sha256((OUT/"result.json").read_bytes()).hexdigest()},separators=(",",":")))
for k,v in res["arms"].items():print("G28C_ARM="+json.dumps({"id":k,"scores":v["scores"],"comparisons":v["comparisons"]},separators=(",",":"),allow_nan=False))
