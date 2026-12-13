"""G27b: conditional recorded composition recurrence; no missing survey zeros."""
from pathlib import Path
import sys, hashlib, io, json, zipfile, itertools
import numpy as np, pandas as pd, openpyxl

zpath,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
raw=zpath.read_bytes()
assert hashlib.sha256(raw).hexdigest()=="8f77bcc540fe76585e427c6e10c7b501d54c2badc98b5a204e1441269e11c4ff"
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    assert z.testzip() is None
    def get(suffix,sha):
        k=[k for k in z.namelist() if k.endswith(suffix)]
        assert len(k)==1,(suffix,k)
        b=z.read(k[0]);assert hashlib.sha256(b).hexdigest()==sha
        return b
    hond=get("biotime675/rawdata.csv","87ae16dff01ee80f929877f13306e0d4e8f156150371d482ef78457dcff56841")
    meta=get("biotime675/metadata.csv","f2a6ac71dc330179db60c6bddb7ee2366ba181589092fc8c62afab87756da797")
    diniz=get("spatiotemporal-bats-flowers-v.1.0.zip","8e3545ad174c63800e74e64296c725ebf60f50ea03fde1921816d268238d71f0")
d=pd.read_csv(io.BytesIO(hond))
m=pd.read_csv(io.BytesIO(meta))
assert len(d)==2532 and len(m)==1
assert str(m.ABUNDANCE_TYPE.iloc[0]).lower()=="count"
required=["ABUNDANCE","valid_name","SAMPLE_DESC","LATITUDE","LONGITUDE","DAY","MONTH","YEAR"]
assert d[required].notna().all().all()
assert (d.ABUNDANCE>=0).all() and (d.ABUNDANCE%1==0).all()
assert d.valid_name.astype(str).str.len().gt(0).all()
d["site"]=d.LATITUDE.astype(str)+"|"+d.LONGITUDE.astype(str)
d["date"]=pd.to_datetime(dict(year=d.YEAR,month=d.MONTH,day=d.DAY))
assert d.groupby("SAMPLE_DESC")[["site","date"]].nunique().eq(1).all().all()
d["camp_suffix"]=d.SAMPLE_DESC.str.split("_",n=5).str[-1]
sites=sorted(d.site.unique());taxa=sorted(d.valid_name.unique());years=sorted(d.YEAR.unique())
assert len(sites)==7 and len(taxa)==55 and years[0]==2006 and years[-1]==2019
dup=int(d.duplicated(["SAMPLE_DESC","valid_name"]).sum())
events=d.groupby("SAMPLE_DESC",sort=True).agg(site=("site","first"),year=("YEAR","first"),date=("date","first"))
piv=d.pivot_table(index="SAMPLE_DESC",columns="valid_name",values="ABUNDANCE",aggfunc="sum",fill_value=0).reindex(index=events.index,columns=taxa,fill_value=0)
Y=piv.to_numpy(float);N=Y.sum(1);assert np.all(Y>=0) and Y.sum()==d.ABUNDANCE.sum()
assert len(events)==809
positive=N>0
# Zero entries here represent no records of that label in a positive, observed sample, not biological absence.
P=np.divide(Y,N[:,None],out=np.zeros_like(Y),where=N[:,None]>0)
assert np.allclose(P[positive].sum(1),1)
S=events.site.to_numpy();J=events.year.to_numpy();K=len(taxa)
u=np.full(K,1/K)
checks=0;maxerr=0.
def eq(a,b,tol=1e-10):
    global checks,maxerr
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape
    e=float(np.max(np.abs(a-b),initial=0));checks+=a.size;maxerr=max(maxerr,e);assert e<tol
def meanvec(mask,weighted):
    # within each observed site-year event equal (or count weighted); years then sites equal
    arr=[]
    for s in sorted(set(S[mask])):
        aa=[]
        for y in sorted(set(J[mask & (S==s)])):
            sel=mask&(S==s)&(J==y)
            assert positive[sel].all()
            aa.append(np.average(P[sel],axis=0,weights=N[sel] if weighted else None))
        arr.append(np.mean(aa,axis=0))
    assert len(arr)>0
    z=np.mean(arr,axis=0);eq(z.sum(),1.);return z
def support(mask,locmin=1,yearmin=2):
    return int(mask.sum())>=5 and len(set(S[mask]))>=locmin and len(set(J[mask]))>=yearmin
def rank(a,b):
    i,j=np.triu_indices(len(a),1);ok=(a[i]>0)&(a[j]>0)&(a[i]!=a[j])
    if not ok.any():return None
    da=a[i][ok]-a[j][ok];db=b[i][ok]-b[j][ok]
    return float(np.mean(np.where(abs(db)<1e-14,.5,da*db>0)))
def evaluate(te,probs,weighted):
    result={}
    for key,p in probs.items():
        eq(p.sum(),1.);assert np.all(p>0)
        ce=-P[te]@np.log(p);tv=.5*np.abs(P[te]-p).sum(1)
        rr=[rank(x,p) for x in P[te]];valid=np.array([v is not None for v in rr])
        w=N[te] if weighted else None
        result[key]={"CE":float(np.average(ce,weights=w)),"TV":float(np.average(tv,weights=w)),
           "rank":float(np.average(np.array([v for v in rr if v is not None]),weights=N[te][valid] if weighted else None)) if valid.any() else None,
           "rank_events":int(valid.sum())}
    return result
def agg(rows,key,metric):
    # fixed equal locations, equal years within location; only informative rows for rank
    a=[]
    for s in sorted(set(r["site"] for r in rows)):
        v=[r["scores"][key][metric] for r in rows if r["site"]==s and r["scores"][key][metric] is not None]
        if v:a.append(np.mean(v))
    return float(np.mean(a)) if a else None
def compare(rows,b,a):
    out={}
    for metric in ["CE","TV","rank"]:
        sign=-1 if metric=="rank" else 1
        def gain(rs):
            z=[r for r in rs if r["scores"][b][metric] is not None and r["scores"][a][metric] is not None]
            if not z:return None
            return sign*(agg(z,b,metric)-agg(z,a,metric))
        g=gain(rows)
        loc={s:gain([r for r in rows if r["site"]==s]) for s in sorted(set(r["site"] for r in rows))}
        locdel=[gain([r for r in rows if r["site"]!=s]) for s in loc]
        yeardel=[gain([r for r in rows if r["year"]!=y]) for y in sorted(set(r["year"] for r in rows))]
        ld=[v for v in locdel if v is not None];yd=[v for v in yeardel if v is not None]
        out[metric]={"gain":g,"site_wins":sum(v is not None and v>1e-12 for v in loc.values()),"sites_estimable":sum(v is not None for v in loc.values()),"site_delete_range":[min(ld),max(ld)] if ld else None,"year_delete_range":[min(yd),max(yd)] if yd else None}
    return out
def run(mode,eps,cut,weighted):
    rows=[];stops=[]
    for s in sites:
        for y in years:
            te=positive&(S==s)&(J==y)&(N>=cut)
            if not te.any():continue
            if mode=="held_year":
                tr=positive&(J!=y);local=tr&(S==s)
                oy=set(J[local]);other=tr&(S!=s)&np.isin(J,list(oy))
                masks={"P0":tr,"L":local,"O":other}
                ok=support(local) and support(other,2)
            elif mode=="held_site":
                tr=positive&(S!=s);masks={"P0":tr};ok=support(tr,3)
            else:
                tr=positive&(S!=s)&(J!=y);masks={"P0":tr};ok=support(tr,3)
            if not ok:
                stops.append({"site":s,"year":int(y),"events":int(te.sum())});continue
            probs={"U":u}
            for key,mask in masks.items():
                assert not np.any(mask&te)
                if mode in ["held_year","double"]:assert not np.any(mask&(J==y))
                if mode in ["held_site","double"]:assert not np.any(mask&(S==s))
                p=meanvec(mask,weighted);probs[key]=(1-eps)*p+eps*u
            rows.append({"site":s,"year":int(y),"events":int(te.sum()),"captures":int(N[te].sum()),"scores":evaluate(te,probs,weighted)})
    if not rows:return {"rows":0,"stops":stops}
    keys=list(rows[0]["scores"]);out={"site_years":len(rows),"sites":len(set(r["site"] for r in rows)),"years":len(set(r["year"] for r in rows)),"events":sum(r["events"] for r in rows),"captures":sum(r["captures"] for r in rows),"stops":stops,"scores":{k:{m:agg(rows,k,m) for m in ["CE","TV","rank"]} for k in keys},"comparisons":{}}
    for b,a in ([("U","P0"),("O","L"),("P0","L")] if mode=="held_year" else [("U","P0")]):out["comparisons"][b+"_"+a]=compare(rows,b,a)
    return out
result={"source":{"rows":len(d),"samples":len(events),"positive_samples":int(positive.sum()),"observed_zero_samples":int((~positive).sum()),"taxa":K,"sites":len(sites),"years":years,"captures":int(Y.sum()),"duplicate_label_sample_rows":dup,
"site_years":int(events.groupby(["site","year"]).ngroups),"unique_site_dates":int(events.groupby(["site","date"]).ngroups),"camp_suffix_counts_by_site":d.groupby("site").camp_suffix.nunique().astype(int).tolist(),"sample_count_range":[int(N.min()),int(N.max())],"license":str(m.LICENSE.iloc[0])},"arms":{}}
for mode in ["held_year","held_site","double"]:
    for tag,eps,cut,weighted in [("main",.02,1,False),("smooth005",.005,1,False),("smooth05",.05,1,False),("target5",.02,5,False),("countweighted",.02,1,True)]:
        result["arms"][mode+"_"+tag]=run(mode,eps,cut,weighted)
# Independent Diniz schema inspection; no matching based on guessed keys.
ds=[]
with zipfile.ZipFile(io.BytesIO(diniz)) as z:
    assert z.testzip() is None
    for name in z.namelist():
        if not name.endswith(".xlsx"):continue
        w=openpyxl.load_workbook(io.BytesIO(z.read(name)),read_only=True,data_only=True)
        for sh in w:
            arr=[list(r) for r in sh.values];arr=[r for r in arr if any(x is not None for x in r)]
            hdr=[str(x) if x is not None else None for x in arr[0]]
            # No individual-level source rows in persisted summary.
            ds.append({"file":Path(name).name,"sheet":sh.title,"rows_nonempty":len(arr),"columns":sh.max_column,"header":hdr,"column_nonmissing":[sum(i<len(r) and r[i] is not None for r in arr[1:]) for i in range(len(hdr))],"column_distinct":[len(set(str(r[i]) for r in arr[1:] if i<len(r) and r[i] is not None)) for i in range(len(hdr))]})
result["diniz_schema"]=ds;result["audit"]={"checks":checks,"max_error":maxerr}
(out/"summary.json").write_text(json.dumps(result,indent=2,default=lambda x:x.item() if hasattr(x,"item") else str(x),allow_nan=False)+"\n")
print("G27B_SOURCE="+json.dumps({"source":result["source"],"audit":result["audit"],"summary_sha256":hashlib.sha256((out/"summary.json").read_bytes()).hexdigest()},default=lambda x:x.item() if hasattr(x,"item") else str(x),separators=(",",":"),allow_nan=False))
for k,v in result["arms"].items():print("G27B_ARM="+json.dumps({"id":k,**v},separators=(",",":"),allow_nan=False))
for s in ds:print("G27B_DINIZ="+json.dumps(s,separators=(",",":"),allow_nan=False))
