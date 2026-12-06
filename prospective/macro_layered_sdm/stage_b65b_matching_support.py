"""B65B frozen same-network fruit-width support; no ecological score."""
import hashlib,io,json,sys,zipfile,itertools
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(ok,m):
    if not bool(ok):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def zread(p,pin):
    b=p.read_bytes();require(sha(b)==pin,str(p)+" hash");z=zipfile.ZipFile(io.BytesIO(b));require(z.testzip() is None,"CRC");return z
def read(z,n,pin=None):
    a=[p for p in z.namelist() if p==n or p.endswith("/"+n)];require(len(a)==1,n+" unique")
    b=z.read(a[0])
    if pin:require(sha(b)==pin,n+" member hash")
    return pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False)
def norm(v):return " ".join(str(v).strip().casefold().replace("_"," ").split())
def boolean(s):
    t=s.astype(str).str.lower();require(t.isin(["true","false"]).all(),"bool");return t.eq("true")
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
B=zread(ROOT/"prospective/macro_layered_sdm/results/b65a/verified_exports.zip","dc47c8591ac70fcc62efeb121b2ee32a7b93c6b46fc59b704287976e67e60a8b")
L=read(B,"support/raw_link_mapping_trait_geography.csv","399a91fa5ebab97b22f3fd9657a6d8082ceb3ef6fa4d31b99f956b64ac026993")
P=read(B,"support/b58p_pair_support_before_predictor_filter.csv","b6c7488bbe1f42aeaa984d4ec0589193ace036739f6b9ab4d3623a5785b1c6cb")
Q=read(B,"source/net_long_s1_1917_reconciliation.csv","4a8af4dc13ff8f9e326720e25cd68ef7d9274d99c9b56adaaf994d6eea16f9d4")
S=read(B,"provenance/study_admission_status.csv","9f3a7de468524366c83033db48e837ddb964e70332a392937a161c6cfd7e0113")
require(len(L)==len(Q)==1917 and L.source_excel_row.is_unique and Q.source_excel_row.is_unique and S.study_id.is_unique and len(S)==62,"source roster")
A=L.merge(Q[["source_excel_row","study.id","net.id","bat","original_source_status"]],on="source_excel_row",validate="one_to_one",suffixes=("","_reconciled"))
require(A.study_id.eq(A["study.id"]).all() and A.network_id.eq(A["net.id"]).all() and A.bat.eq(A.bat_reconciled).all(),"exact row keys")
A=A.merge(S[["study_id","admission_status","verified_field_independent","original_citation","localities","countries","s1_single_year_values"]],on="study_id",validate="many_to_one")
require((A.original_source_status=="ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK").sum()==1860,"source positive census")
require((S.admission_status=="EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP").sum()==18 and not boolean(S.verified_field_independent).any(),"provenance gate")
C=zread(ROOT/"recovered/combine.zip","95a23348f439c8dff9545427509653e19a1bc6092b0e4ff8b4830f51e7b86b91")
a=read(C,"combine_reported.csv","14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92")
b=read(C,"combine_sources.csv","f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200")
k=["order","iucn2020_binomial","phylacine_binomial"]
require(len(a)==len(b)==6263 and not a.duplicated(k).any() and not b.duplicated(k).any(),"COMBINE keys")
a=a[k+["family","genus","adult_mass_g"]].merge(b[k+["adult_mass_g"]],on=k,suffixes=("","_source"),validate="one_to_one")
a=a[a.order.str.casefold()=="chiroptera"].copy();a["name"]=a.iucn2020_binomial.map(norm)
a["same_name"]=a.name==a.phylacine_binomial.map(norm)
a["mass"]=pd.to_numeric(a.adult_mass_g,errors="coerce");bad=a.adult_mass_g_source.str.casefold().str.strip()
good=a.same_name&~a.name.duplicated(keep=False)&np.isfinite(a.mass)&(a.mass>0)&~bad.isin(["","na","nan","unknown"])&~bad.str.contains("imput|split from",regex=True)
mass=a[good].set_index("name").sort_index();require(len(mass)>100 and mass.index.is_unique,"reported mass roster")
W=zread(ROOT/"recovered/b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213")
wt=read(W,"fine_trait_mapping.csv");wt["name"]=wt.species.map(norm)
for col in ["AR","WL_N_m2"]:wt[col]=pd.to_numeric(wt[col],errors="coerce")
ok=np.isfinite(wt[["AR","WL_N_m2"]]).all(axis=1)&(wt[["AR","WL_N_m2"]]>0).all(axis=1)
wing=wt[ok].set_index("name").sort_index();require(len(wing)==264 and wing.index.is_unique,"wing exact roster")
scope="Phyllostomidae_exclude_18_publications_keep_ambiguous_aliases_separate_upper_bound"
p=P[P.scope.eq(scope)&P.domain.eq("fruit")].copy()
keys=["study_id","network_id","bat_a","bat_b"]
require(len(p)==33 and not p.duplicated(keys).any(),"fixed candidate pairs")
D=A[boolean(A.qualified_binomial)&A.range_family.eq("Phyllostomidae")&~boolean(A.confirmed_publication_overlap)].copy()
unit=[];ports={}
for (study,network,bat),q in D.groupby(["study_id","network_id","bat"]):
    den=q.plant.nunique();f=q[boolean(q.has_fruit)];v=f[f.original_source_status.eq("ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK")]
    require(den>0 and set(v.accepted_id)<=set(f.accepted_id) and "" not in set(f.accepted_id),"plant support")
    st=q.admission_status.unique();require(len(st)==1,"source status")
    u={"study_id":study,"network_id":network,"bat":bat,"citation_component":q.citation_component.iloc[0],"den_original_names":den,"fruit_ids":f.accepted_id.nunique(),"fruit_covered_names":f.plant.nunique(),"verified_fruit_ids":v.accepted_id.nunique(),"verified_covered_names":v.plant.nunique(),"fruit_coverage":f.plant.nunique()/den,"verified_coverage":v.plant.nunique()/den,"admitted_prior":f.accepted_id.nunique()>=3 and f.plant.nunique()/den>=.5,"source_positive_gate":v.accepted_id.nunique()>=3 and v.plant.nunique()/den>=.5,"mass_present":bat in mass.index,"wing_present":bat in wing.index,"admission_status":st[0],"independence_verified":False,"food_ids":"|".join(sorted(set(f.accepted_id))),"verified_food_ids":"|".join(sorted(set(v.accepted_id)))}
    require(not u["source_positive_gate"] or u["admitted_prior"],"nested support")
    unit.append(u);ports[study,network,bat]=u
U=pd.DataFrame(unit);U.to_csv(OUT/"network_bat_support.csv",index=False)
replay=[]
for (study,network),q in U[U.admitted_prior].groupby(["study_id","network_id"]):
    for a,b in itertools.combinations(sorted(q.bat),2):replay.append((study,network,a,b))
require(set(replay)==set(map(tuple,p[keys].to_numpy())) and len(replay)==33,"B65A pair replay")
records=[]
for q in p.itertuples(index=False):
    a=ports[q.study_id,q.network_id,q.bat_a];b=ports[q.study_id,q.network_id,q.bat_b]
    require(a["admission_status"]==b["admission_status"] and a["citation_component"]==b["citation_component"],"same source pair")
    records.append({**{k:getattr(q,k) for k in keys+["area","group"]},"citation_component":a["citation_component"],"source_positive_both":a["source_positive_gate"] and b["source_positive_gate"],"mass_both":a["mass_present"] and b["mass_present"],"wing_both":a["wing_present"] and b["wing_present"],"source_status":a["admission_status"],"explicit_hold":a["admission_status"].startswith("HOLD_"),"verified_independent":False,"mass_missing":"|".join(x["bat"] for x in [a,b] if not x["mass_present"]),"wing_missing":"|".join(x["bat"] for x in [a,b] if not x["wing_present"]),"source_positive_fail_bats":"|".join(x["bat"] for x in [a,b] if not x["source_positive_gate"])})
R=pd.DataFrame(records);R.to_csv(OUT/"pair_predictor_source_audit.csv",index=False)
def count(d):
    bs=set(d.bat_a)|set(d.bat_b);g={x.split()[0] for x in bs};r=d.citation_component.nunique()
    return {"pair_site_rows":len(d),"bats":len(bs),"genera":len(g),"study_ids":d.study_id.nunique(),"citation_components":r,"networks":len(d[["study_id","network_id"]].drop_duplicates()),"groups":len(set(d.group)-{""}),"gate":len(d)>=20 and len(bs)>=10 and len(g)>=5 and r>=10}
out={"stage":"B65B","effects_scored":False,"mass_roster":len(mass),"wing_roster":len(wing),"counts":{}}
for lab,mask in [("prior",np.ones(len(R),bool)),("source_positive",R.source_positive_both),("mass",R.mass_both),("mass_source_positive",R.mass_both&R.source_positive_both),("mass_source_positive_no_explicit_hold",R.mass_both&R.source_positive_both&~R.explicit_hold),("wing",R.wing_both),("wing_source_positive",R.wing_both&R.source_positive_both),("wing_source_positive_no_explicit_hold",R.wing_both&R.source_positive_both&~R.explicit_hold),("independent_admitted",R.verified_independent)]:
    out["counts"][lab]=count(R[mask])
# Review only the potentially eligible source units; publication mismatch does not certify field independence.
cand=R[R.mass_both&R.source_positive_both]
review=[]
for st,q in cand.groupby("study_id"):
    v=S[S.study_id.eq(st)].iloc[0];c=count(q)
    review.append({"study_id":st,"citation":v.original_citation,"source_status":v.admission_status,"localities":v.localities,"countries":v.countries,"reported_year":v.s1_single_year_values,"pairs":c["pair_site_rows"],"bats":c["bats"],"species":"|".join(sorted(set(q.bat_a)|set(q.bat_b))),"without_this_study":count(cand[cand.study_id!=st]),"field_independent":False})
review.sort(key=lambda x:(-x["pairs"],x["study_id"]))
pd.DataFrame(review).to_csv(OUT/"mass_candidate_study_review.csv",index=False)
out["mass_review_candidates"]=review
out["limits"]="Source/predictor count audit on frozen fixed S1 cohort; no positive-link identity inference beyond B65A, no field independence inferred, no fruit size effects, height, causal selection, or p-values."
(OUT/"result.json").write_text(dump(out));print("B65B_RESULT",dump(out),flush=True)
