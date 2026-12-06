"""B60E: source-pinned within-taxon recorded crop-height and presentation diagnostics."""
import hashlib,io,json,re,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
def openz(f,pin):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" SHA");z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,"CRC");return z
def member(z,n,pin=None):
    q=[x for x in z.namelist() if x.endswith(n)];req(len(q)==1,n+" unique");b=z.read(q[0])
    if pin:req(sha(b)==pin,n+" SHA")
    return b
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def binomial(s):return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",s)) and s.split()[1] not in {"sp","spp","unknown","indet","cf","aff"}
Z=openz("b60d.zip","0d462ed4897f3797dc6f388bd93f174770c59bbb0764e653f2db5a71e724da4a")
a=member(Z,"84dbae1552ac_mwplant_with_fruit_means.xlsx","84dbae1552ac948a2ffc592ea8bc576827a65c4127c6fcb714d7a52417d4bbd7")
b=member(Z,"f7c1e7185854_mwplant_with_col_modes.xlsx","f7c1e7185854c3313169a2b8414aeb1a2d2e81ed84768b9e8f70ee36ca8008d2")
COL=["Plant_ID","Elevation_m","Transect","Species_Full","ripeness","P_Height_m","P_DBH_cm","P_Growth_Form","F_Presentation","F_Min_Height_m","F_Max_Height_m","F_Abundance_P","F_Abundance_G"]
def read(raw,sheet,n):
    d=pd.read_excel(io.BytesIO(raw),sheet_name=sheet,dtype=str,keep_default_na=False)
    req(len(d)==n and set(COL)<=set(d.columns),"source sheet shape "+sheet)
    d=d[COL].copy()
    for k in COL:d[k]=d[k].str.strip()
    return d
R=read(a,"Ripe Only",1062);Q=read(b,"Ripe Only",1062);A=read(a,"mwplant_with_fruit_means",2711)
def canon(d):
    # Numeric formatting can differ across author sheets; compare parsed values and exact labels.
    v=d.copy()
    for c in ["Elevation_m","P_Height_m","P_DBH_cm","F_Min_Height_m","F_Max_Height_m","F_Abundance_P","F_Abundance_G"]:
        v[c]=pd.to_numeric(v[c],errors="coerce").round(9)
    return v.sort_values(COL[:4]).reset_index(drop=True)
p,q=canon(R),canon(Q)
req(p.equals(q),"ripe source-copy identity")
def dedup(d,tag):
    d=d.copy();n=len(d);req(d.Plant_ID.ne("").all(),"missing plant ID")
    d=d.drop_duplicates()
    bad=set(d.loc[d.Plant_ID.duplicated(False),"Plant_ID"])
    d[d.Plant_ID.isin(bad)].to_csv(OUT/(tag+"_conflicting_ids.csv"),index=False)
    d=d[~d.Plant_ID.isin(bad)].copy()
    req(d.Plant_ID.is_unique,"unique plant")
    d["taxon"]=d.Species_Full.map(norm)
    d["site"]=d.Elevation_m.astype(str)+"_"+d.Transect.astype(str)
    d["strict_binomial"]=d.taxon.map(binomial)
    for k in ["Elevation_m","P_Height_m","P_DBH_cm","F_Min_Height_m","F_Max_Height_m","F_Abundance_P","F_Abundance_G"]:d[k]=pd.to_numeric(d[k],errors="coerce")
    d["present"]=d.F_Presentation.str.upper()
    d["mid"]=(d.F_Min_Height_m+d.F_Max_Height_m)/2
    d["width"]=d.F_Max_Height_m-d.F_Min_Height_m
    d["valid_bounds"]=np.isfinite(d.F_Min_Height_m)&np.isfinite(d.F_Max_Height_m)&(d.F_Min_Height_m>=0)&(d.F_Max_Height_m>=d.F_Min_Height_m)
    d["valid_size"]=np.isfinite(d.P_Height_m)&np.isfinite(d.P_DBH_cm)&(d.P_Height_m>0)&(d.P_DBH_cm>0)
    d["above_plant"]=d.valid_bounds&np.isfinite(d.P_Height_m)&(d.F_Max_Height_m>d.P_Height_m+1e-9)
    d["attached"]=d.present.isin(["C","R","C/R"])
    d["primary"]=d.valid_bounds&d.valid_size&d.attached&d.taxon.ne("")
    d.to_csv(OUT/(tag+"_plant_audit.csv"),index=False)
    return d,{"input_rows":n,"unique_plants":len(d),"conflicting_ids":len(bad),"taxa":d.taxon.nunique(),"strict_taxa":d.loc[d.strict_binomial,"taxon"].nunique(),"sites":d.site.nunique(),"presentation":d.present.value_counts().to_dict(),"ripeness":d.ripeness.value_counts().to_dict(),"valid_bounds":int(d.valid_bounds.sum()),"valid_size":int(d.valid_size.sum()),"above_plant":int(d.above_plant.sum()),"primary":int(d.primary.sum())}
# Pre-score source reconciliation: the all-stage table can contain multiple ripeness
# records for one plant. Do not demand subset equality after conflict removal.
# Check physical identity across raw tables first; same ID with conflicting taxon/site
# is excluded from both arms. Ripe source agreement is separately verified above.
raw_ripe_ids=set(R.Plant_ID);raw_all_ids=set(A.Plant_ID)
identity=["Elevation_m","Transect","Species_Full"]
both=pd.concat([R[["Plant_ID",*identity]],A[["Plant_ID",*identity]]],ignore_index=True)
for k in identity:both[k]=both[k].map(norm)
bad_identity=set(both.groupby("Plant_ID")[identity].nunique().max(axis=1).loc[lambda x:x>1].index)
both[both.Plant_ID.isin(bad_identity)].to_csv(OUT/"cross_table_identity_conflicts.csv",index=False)
raw_missing=raw_ripe_ids-raw_all_ids
R[R.Plant_ID.isin(raw_missing)].to_csv(OUT/"ripe_ids_absent_from_raw_all.csv",index=False)
R,ra=dedup(R[~R.Plant_ID.isin(bad_identity)],"ripe")
A,aa=dedup(A[~A.Plant_ID.isin(bad_identity)],"all_fruiting")
after_missing=set(R.Plant_ID)-set(A.Plant_ID)
recon={"raw_ripe_ids":len(raw_ripe_ids),"raw_all_ids":len(raw_all_ids),"raw_ripe_missing_from_all":sorted(raw_missing),"cross_table_conflicting_physical_ids":sorted(bad_identity),"ripe_ids_not_in_dedup_all":sorted(after_missing),"dedup_all_removed_ripe_ids":sorted(after_missing-raw_missing),"ripe_source_copy_agreement":True,"sensitivity_note":"All-stage sensitivity is independently deduplicated; not asserted to be a superset of the ripe cohort. No plant ID is counted twice within an arm."}
(OUT/"reconciliation.json").write_text(dump(recon));print("B60E_RECONCILIATION",dump(recon),flush=True)
# Source support diagnostics frozen prior to model outcomes.
def summarize_support(d):
    return {"plants":len(d),"taxa":d.taxon.nunique(),"strict_taxa":d.loc[d.strict_binomial,"taxon"].nunique(),"sites":d.site.nunique(),"elevations":sorted(d.Elevation_m.unique().tolist()),"multi_individual_taxa":int((d.groupby("taxon").size()>=2).sum()),"multi_elevation_taxa":int((d.groupby("taxon").Elevation_m.nunique()>=2).sum()),"multi_site_taxa":int((d.groupby("taxon").site.nunique()>=2).sum())}
D=R[R.primary].copy();DP=D[~D.above_plant].copy();DS=D[D.strict_binomial].copy();DA=A[A.primary].copy()
P=R[R.present.isin(["C","R"])&R.valid_size&R.taxon.ne("")].copy()
PA=A[A.present.isin(["C","R"])&A.valid_size&A.taxon.ne("")].copy()
def pres_summary(d,tag):
    t=d.groupby("taxon").agg(n=("Plant_ID","size"),n_codes=("present","nunique"),n_sites=("site","nunique"),n_elev=("Elevation_m","nunique")).reset_index()
    both=t[t.n_codes==2];same=d.groupby(["taxon","site"]).present.nunique().reset_index();ss=set(same.loc[same.present==2,"taxon"])
    counts=d.groupby(["taxon","present"]).size().unstack(fill_value=0).reset_index();t.merge(counts,on="taxon").to_csv(OUT/(tag+"_taxon_presentation.csv"),index=False)
    return {**summarize_support(d),"both_C_R_taxa":len(both),"both_same_site_taxa":len(ss),"both_taxon_labels":both.taxon.tolist(),"C_R_counts":d.present.value_counts().to_dict()}
def variance(d,tag):
    y=np.log1p(d.mid);mu=y.mean();means=d.assign(y=y).groupby("taxon").y.transform("mean")
    within=float(((y-means)**2).sum());between=float(((means-mu)**2).sum());total=float(((y-mu)**2).sum())
    req(abs(within+between-total)<1e-8,"SS closure")
    g=d.assign(y=y).groupby("taxon").y
    v=g.var(ddof=0);n=g.size();z=v[n>=2]
    q=d.groupby("taxon").agg(n=("Plant_ID","size"),sites=("site","nunique"),elevations=("Elevation_m","nunique"),mid_min=("mid","min"),mid_max=("mid","max"),mid_median=("mid","median"),width_median=("width","median")).reset_index()
    q["mid_span"]=q.mid_max-q.mid_min;q.to_csv(OUT/(tag+"_height_taxon_summary.csv"),index=False)
    rep=q[q.n>=2]
    return {"within_ss":within,"between_ss":between,"total_ss":total,"within_fraction":within/total,"repeated_taxa":len(rep),"median_taxon_midpoint_span_m":float(rep.mid_span.median()),"median_taxon_within_log_variance":float(z.median()),"median_crop_interval_width_m":float(d.width.median()),"median_midpoint_m":float(d.mid.median()),"min_recorded_m":float(d.F_Min_Height_m.min()),"max_recorded_m":float(d.F_Max_Height_m.max()),"above_plant_rows":int(d.above_plant.sum())}
# Freeze the support and source identities on disk before fit; endpoints already specified.
support={"reconciliation":recon,"ripe":ra,"all_fruiting":aa,"height_primary":summarize_support(D),"height_plausible":summarize_support(DP),"height_exact_binomial":summarize_support(DS),"height_all":summarize_support(DA),"presentation_primary":summarize_support(P),"presentation_all":summarize_support(PA)}
(OUT/"support.json").write_text(dump(support));print("B60E_SUPPORT",dump(support),flush=True)
def features(d):
    return np.column_stack([np.log1p(d.P_Height_m),np.log1p(d.P_DBH_cm),d.Elevation_m/1000,d.present.eq("C").astype(float),d.present.eq("C/R").astype(float)])
def fit_pred(train,test,ytrain,xtrain,xtest,cols):
    # Exact training-group mean baseline; pooled ridge on within-group deviations.
    ts=train.taxon.to_numpy();ss=test.taxon.to_numpy()
    mY=pd.Series(ytrain).groupby(ts).mean();base=np.array([mY.loc[s] for s in ss])
    if not cols:return base
    X=xtrain[:,cols];Z=xtest[:,cols]
    mX=pd.DataFrame(X).groupby(ts).mean()
    X=X-mX.loc[ts].to_numpy();Z=Z-mX.loc[ss].to_numpy()
    yy=ytrain-mY.loc[ts].to_numpy()
    sd=X.std(0);keep=sd>1e-12
    if not keep.any():return base
    X=X[:,keep]/sd[keep];Z=Z[:,keep]/sd[keep]
    w=np.eye(X.shape[1])*.05
    c=np.linalg.solve(X.T@X/len(X)+w,X.T@yy/len(X))
    check=np.linalg.lstsq(np.vstack([X/np.sqrt(len(X)),np.eye(X.shape[1])*np.sqrt(.05)]),np.r_[yy/np.sqrt(len(X)),np.zeros(X.shape[1])],rcond=None)[0]
    req(np.allclose(c,check,atol=1e-9,rtol=1e-9),"ridge independent replay")
    return base+Z@c
def evaluate(d,tag,group,target):
    d=d.reset_index(drop=True).copy();x=features(d)
    y=np.log1p(d.mid.to_numpy()) if target=="height" else d.present.eq("C").to_numpy(float)
    models={"S":[],"SH":[0],"SHD":[0,1],"SHDE":[0,1,2]}
    if target=="height":models["SHDEP"]=[0,1,2,3,4]
    rows=[];audit=[]
    for held in sorted(d[group].unique()):
        tr=d[group].ne(held).to_numpy();te=~tr
        train=d[tr]
        g=train.groupby("taxon").agg(n=("Plant_ID","size"),sites=("site","nunique"))
        elig=set(g[(g.n>=3)&(g.sites>=2)].index)
        test=te&d.taxon.isin(elig).to_numpy();n=int(test.sum())
        audit.append({"held":str(held),"candidate":int(te.sum()),"eligible":n,"test_taxa":d.loc[test,"taxon"].nunique()})
        if not n:continue
        # All models share exact test and training support; training-only centered features.
        tr=tr&d.taxon.isin(elig).to_numpy()
        dt=d[tr];de=d[test]
        p={}
        for m,c in models.items():
            pred=fit_pred(dt,de,y[tr],x[tr],x[test],c)
            if target=="presentation":pred=np.clip(pred,0,1)
            req(np.isfinite(pred).all(),"finite prediction");p[m]=pred
        for j,(ii,r) in enumerate(de.iterrows()):
            rows.append({"held":str(held),"plant":r.Plant_ID,"taxon":r.taxon,"site":r.site,"elevation":r.Elevation_m,"y":float(y[ii]),**{m:float(v[j]) for m,v in p.items()}})
    pd.DataFrame(audit).to_csv(OUT/(tag+"_"+group+"_fold_support.csv"),index=False)
    if not rows:return {"status":"SUPPORT_STOP","folds":0,"plants":0,"taxa":0}
    z=pd.DataFrame(rows);req(z.plant.is_unique,"one held prediction per plant")
    z.to_csv(OUT/(tag+"_"+group+"_predictions.csv"),index=False)
    loss=z[["held","taxon"]].copy()
    for m in models:loss[m]=(z.y-z[m])**2
    ft=loss.groupby(["held","taxon"])[list(models)].mean();fold=ft.groupby("held").mean();fold.to_csv(OUT/(tag+"_"+group+"_fold_losses.csv"))
    av=fold.mean().to_dict();gains={}
    for a,b in zip(list(models)[:-1],list(models)[1:]):
        v=fold[a]-fold[b];gains[a+"_"+b]={"absolute":float(v.mean()),"relative":float(v.mean()/av[a]) if av[a]>0 else None,"positive_folds":int((v>1e-12).sum()),"negative_folds":int((v<-1e-12).sum()),"fold_gain":v.to_dict()}
    broad=len(fold)>=4 and z.taxon.nunique()>=10 and len(z)>=50
    return {"status":"SUPPORT_PASS" if broad else "SUPPORT_STOP","folds":len(fold),"plants":len(z),"taxa":z.taxon.nunique(),"coverage":len(z)/len(d),"losses":av,"gains":gains}
result={"stage":"B60E","source":"Hazell 2025 Mt Wilhelm one mountain; copied sheets agreement, no independent site replication","support":support,"height_variance":variance(D,"ripe_primary"),"presentation_variation":{"ripe":pres_summary(P,"ripe"),"all":pres_summary(PA,"all")},"height":{},"presentation":{}}
for tag,d in [("ripe_primary",D),("ripe_plausible",DP),("ripe_exact_binomial",DS),("all_fruiting",DA)]:
    result["height"][tag]={g:evaluate(d,"height_"+tag,g,"height") for g in ["Elevation_m","site"]}
for tag,d in [("ripe_primary",P),("all_fruiting",PA)]:
    result["presentation"][tag]={g:evaluate(d,"presentation_"+tag,g,"presentation") for g in ["Elevation_m","site"]}
# Source-only exact diet overlap using ripe recorded species. Not a diet association score.
O=openz("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90")
L=pd.read_csv(io.BytesIO(member(O,"fruit_resource_ledger.csv")),dtype=str,keep_default_na=False)
T=pd.read_csv(io.BytesIO(member(O,"all_reference_region_rows.csv")),dtype=str,keep_default_na=False)
ban=set(T.loc[T.country_region.str.contains("papua new guinea",case=False,regex=False)|T.country_region.isin(["unknown","magagascar"]),"reference"])
z=set(D.loc[D.strict_binomial,"taxon"])
def overlap(l,tag):
    l=l.copy();orig=l.plant.map(norm);acc=l.accepted_name.map(norm);conflict=orig.isin(z)&acc.isin(z)&orig.ne(acc)
    l=l[~conflict].copy();orig=l.plant.map(norm);acc=l.accepted_name.map(norm);l["plant_match"]=orig.where(orig.isin(z),acc)
    l=l[l.plant_match.isin(z)];l.to_csv(OUT/(tag+"_matched.csv"),index=False)
    counts=l.groupby("bat").plant_match.nunique();good=counts[counts>=3]
    return {"rows":len(l),"plant_taxa":l.plant_match.nunique(),"bats":len(counts),"pairs":len(l[["bat","plant_match"]].drop_duplicates()),"bats_ge3":len(good),"genera_ge3":len(set(s.split()[0] for s in good.index)),"bat_counts":counts.to_dict()}
result["diet_support"]={"all":overlap(L,"diet_all"),"external":overlap(L[~L.reference.isin(ban)],"diet_external"),"excluded_refs":len(ban)}
result["limits"]="Outcome is recorded crop extrema midpoint, not abundance distribution or bat height. Same-species comparisons of different plants, not plasticity. Single mountain, six elevation sites; site folds are transects. No causal elevation, adaptation or independent macro claim."
(OUT/"result.json").write_text(dump(result))
# Log compact result; all per-fold values remain artifact.
for kind in ["height","presentation"]:
    for arm,folds in result[kind].items():
        for g,v in folds.items():
            w={**v,"gains":{k:{a:b for a,b in x.items() if a!="fold_gain"} for k,x in v.get("gains",{}).items()}}
            print("B60E_SCORE",kind,arm,g,dump(w),flush=True)
print("B60E_SUMMARY",dump({k:v for k,v in result.items() if k not in ["height","presentation"]}),flush=True)
