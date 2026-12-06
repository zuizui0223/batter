"""B65C source-date and geographic overlap diagnostic; no ecological effects or source certification."""
import hashlib,io,json,sys,zipfile,math
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(ok,m):
    if not bool(ok):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def arc(p,pin):
    b=p.read_bytes();require(sha(b)==pin,str(p)+" hash");z=zipfile.ZipFile(io.BytesIO(b));require(z.testzip() is None,"CRC");return z
def read(z,n,pin=None):
    a=[v for v in z.namelist() if v==n or v.endswith("/"+n)];require(len(a)==1,n+" unique")
    b=z.read(a[0]);require(pin is None or sha(b)==pin,n+" hash")
    return pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False)
def flag(x):return x.astype(str).str.lower().eq("true")
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
B=arc(ROOT/"prospective/macro_layered_sdm/results/b65a/verified_exports.zip","dc47c8591ac70fcc62efeb121b2ee32a7b93c6b46fc59b704287976e67e60a8b")
A=arc(ROOT/"recovered/b65b.zip","32f8474933d31eee06e4b8fd2d94e611056d400ba2dea1e900aae5572a282068")
P=read(A,"pair_predictor_source_audit.csv");require(len(P)==33,"pair roster")
Q=P[flag(P.mass_both)&flag(P.source_positive_both)&~flag(P.explicit_hold)].copy()
require(len(Q)==25 and Q.study_id.nunique()==11,"mass candidate roster")
old=read(B,"provenance/neobat_site_sampling_metadata.csv","5801bd1b19d9221255b44ee42eb7a210ef864d10732d3239fd68f5e2ca78f5ad")
refs=read(B,"provenance/neobat_169_references.csv","8b267908f5face31f01231852a679bd832eb6a3afc1607e0e2ee97dba5587030")
require(len(old)==200 and old.SiteCode.is_unique and len(refs)==169 and refs.RefCode.is_unique,"prior sites")
meta=read(B,"support/raw_link_mapping_trait_geography.csv","399a91fa5ebab97b22f3fd9657a6d8082ceb3ef6fa4d31b99f956b64ac026993")
ev=json.loads((ROOT/"prospective/macro_layered_sdm/B65C_FIELD_METHOD_REVIEW.json").read_text());E=pd.DataFrame(ev);require(E.study.is_unique and set(E.study)==set(Q.study_id),"review roster")
old=old.merge(refs[["RefCode","Reference"]],on="RefCode",validate="many_to_one")
for c in ["Latitude","Longitude","YearStart","YearEnd"]:old[c+"_num"]=pd.to_numeric(old[c],errors="coerce")
def dist(lat,lon,ys,xs):
    a,b=np.radians([lat,lon]);ys=np.radians(ys);xs=np.radians(xs)
    z=np.sin((ys-a)/2)**2+np.cos(a)*np.cos(ys)*np.sin((xs-b)/2)**2
    return 6371.0088*2*np.arcsin(np.sqrt(np.clip(z,0,1)))
rows=[];sums=[]
for r in E.itertuples(index=False):
    pq=Q[Q.study_id.eq(r.study)];md=meta[meta.study_id.eq(r.study)]
    coords=md[["latitude","longitude"]].drop_duplicates()
    dd=old.copy();all_d=[]
    for la,lo in coords.itertuples(index=False):
        la,lo=float(la),float(lo)
        require(np.isfinite([la,lo]).all(),"candidate coordinate")
        all_d.append(dist(la,lo,dd.Latitude_num.to_numpy(float),dd.Longitude_num.to_numpy(float)))
    vv=np.stack(all_d);safe=np.isfinite(vv).any(0);d=np.full(len(dd),np.nan);d[safe]=np.nanmin(vv[:,safe],axis=0)
    dd["min_candidate_point_distance_km"]=d
    # If a prior study interval is missing, overlap is unknown, not false.
    known=np.isfinite(dd.YearStart_num)&np.isfinite(dd.YearEnd_num)&(dd.YearStart_num>1800)&(dd.YearEnd_num>=dd.YearStart_num)
    field=bool(pd.notna(r.start)&pd.notna(r.end))
    dd["time_relation"]=np.where(known&field,np.where((dd.YearStart_num<=r.end)&(dd.YearEnd_num>=r.start),"POTENTIAL_YEAR_OVERLAP","YEAR_RANGES_DISJOINT"),"UNKNOWN")
    dd["study_id"]=r.study
    for _,x in dd.iterrows():
        rows.append({"study_id":r.study,"old_ref":x.RefCode,"old_site":x.SiteCode,"old_locality":x.Locality,"old_reference":x.Reference,"old_precision":x.get("Precision",""),"old_year_start":x.YearStart,"old_year_end":x.YearEnd,"distance_km":x.min_candidate_point_distance_km,"time_relation":x.time_relation})
    nearest=dd.sort_values(["min_candidate_point_distance_km","RefCode","SiteCode"]).iloc[0]
    c100=dd.min_candidate_point_distance_km.le(100);c50=dd.min_candidate_point_distance_km.le(50);c25=dd.min_candidate_point_distance_km.le(25)
    def diag(v):return {"sites":int(v.sum()),"overlap_years":int((v&dd.time_relation.eq("POTENTIAL_YEAR_OVERLAP")).sum()),"unknown_years":int((v&dd.time_relation.eq("UNKNOWN")).sum())}
    sums.append({"study_id":r.study,"pairs":len(pq),"candidate_source_points":len(coords),"network_ids":"|".join(sorted(set(pq.network_id))),"field_years_recovered":field,"evidence_level":r.level,"nearest_old_site":nearest.SiteCode,"nearest_old_ref":nearest.RefCode,"nearest_old_locality":nearest.Locality,"nearest_km":float(nearest.min_candidate_point_distance_km),"nearest_time_relation":nearest.time_relation,"within25":diag(c25),"within50":diag(c50),"within100":diag(c100),"unknown_distance_sites":int((~safe).sum()),"field_independent_certified":False})
T=pd.DataFrame(rows);require(len(T)==2200,"all candidate vs old site comparisons")
T.to_csv(OUT/"all_candidate_neobat_site_distances.csv",index=False)
E.to_csv(OUT/"field_method_review.csv",index=False)
def counts(q):
    b=set(q.bat_a)|set(q.bat_b);r=q.citation_component.nunique();g={x.split()[0] for x in b}
    return {"pairs":len(q),"bats":len(b),"genera":len(g),"refs":r,"gate":len(q)>=20 and len(b)>=10 and len(g)>=5 and r>=10}
with_dates=set(E.loc[E.start.notna()&E.end.notna(),"study"])
not_citation=set(E.loc[~E.level.eq("CITATION_ONLY"),"study"])
out={"stage":"B65C","effect_scoring":False,"fixed_no_explicit_hold":counts(Q),"field_year_range_recovered":counts(Q[Q.study_id.isin(with_dates)]),"methods_or_abstract_recovered":counts(Q[Q.study_id.isin(not_citation)]),"citation_only_studies":sorted(set(Q.study_id)-not_citation),"no_field_dates":sorted(set(Q.study_id)-with_dates),"candidate_site_diagnostics":sums,"independent_admitted":0,"limits":"Distance/overlapping integer years is a screening aid only, not a same-campaign or independence determination. Original network coordinates may be approximate or pooled; no new source admission. Site grain and related publications remain unresolved. Source-method availability is current review status, not a permanent ceiling. No ecological fit."}
(OUT/"result.json").write_text(dump(out));print("B65C_RESULT",dump(out),flush=True)
