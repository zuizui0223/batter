"""FD31B: observed-record trait assignment diagnostic with analytical permutation expectation."""
from pathlib import Path
import hashlib, io, itertools, json, zipfile, sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent
I=Path(sys.argv[1]);O=Path("fd31b_out");O.mkdir(exist_ok=True)
PINS={
"fd21-pinned-forest-input.zip":"c3148b7091311d481305d7c6dbc8b120465410926495f2d5ddba84abbda7b878",
"crane-physical-lsa-crosswalk.zip":"fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09",
"global-acoustic-traits-329.zip":"81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4",
"fd26-reconstructed-metrics.zip":"bd8ba7dd1cd32ba47b37f8157c83d19d0b20f5152e4fd685b34bd8f2e33109a6",
"fd12-elton-pinned.zip":"808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd"}
checks=0;err=0.
def req(x,msg):
    global checks
    if not np.all(x):raise AssertionError(msg)
    checks+=np.asarray(x).size
def close(x,y,tol=1e-10):
    global err
    a,b=np.asarray(x),np.asarray(y)
    req(a.shape==b.shape,"shape");req(np.array_equal(np.isnan(a),np.isnan(b)),"missing")
    good=np.isfinite(a)&np.isfinite(b)
    e=float(np.max(np.abs(a[good]-b[good]))) if good.any() else 0.
    req(e<=tol,"discrepancy "+str(e));err=max(err,e)
def sha(b):return hashlib.sha256(b).hexdigest()
def pin(name):
    p=I/name;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==PINS[name],"source hash "+name)
    z=zipfile.ZipFile(p);req(z.testzip() is None,"CRC "+name);return z
def member(z,name):
    a=[k for k in z.namelist() if k==name or k.endswith("/"+name)]
    req(len(a)==1,"member "+name);return z.read(a[0])
with pin("fd21-pinned-forest-input.zip") as z:
    b=member(z,"field_match.csv");req(sha(b)=="389494143fce36ccb1ac04952c544bcbacfea97f904aa744c38df70756d8a9d6","field SHA")
    f=pd.read_csv(io.BytesIO(b))
req(len(f)==332 and not f.duplicated(["method","forest","species"]).any(),"field keys")
b=(P.parent/"fd4"/"b4_rows.tsv").read_bytes()
req(hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="68a006f63528ab0a8cafcd8a5bb2385ab7a8470c","B4 git blob")
c=pd.read_csv(io.BytesIO(b),sep="\t")
req(len(c)==72 and not c.duplicated(["forest","condition","species"]).any(),"B4 keys")
with pin("crane-physical-lsa-crosswalk.zip") as z:
    b=member(z,"primary_LSA_physical.csv");req(sha(b)=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b","wing CSV hash")
    t=pd.read_csv(io.BytesIO(b))
with pin("global-acoustic-traits-329.zip") as z:
    b=member(z,"candidate_table.csv");req(sha(b)=="69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74","acoustic CSV hash")
    a=pd.read_csv(io.BytesIO(b))
norm=lambda s:s.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
t["species"]=norm(t["scientificName.iucn"]);a["species"]=norm(a.Species)
t=t.set_index("species");a=a.set_index("species")
req(len(t)==280 and len(a)==329 and t.index.is_unique and a.index.is_unique,"trait roster")
F=np.log(t[["AR","WL_N_m2","mass_g_physical"]]);A=np.log(a[["PF","Band","Call  Dur"]])
req(np.isfinite(F).all().all() and np.isfinite(A).all().all(),"positive traits")
F=(F-F.mean())/F.std(ddof=0);A=(A-A.mean())/A.std(ddof=0)
names=sorted(set(F.index)&set(A.index));req(len(names)==164,"164 roster")
with pin("fd26-reconstructed-metrics.zip") as z:
    with np.load(io.BytesIO(member(z,"reconstructed_primary_metrics.npz")),allow_pickle=False) as ar:
        cn=ar["species"].astype(str).tolist()
req(len(cn)==146 and len(set(cn))==146 and set(cn)<=set(names),"146 roster")
with pin("fd12-elton-pinned.zip") as z:
    el=pd.read_csv(io.BytesIO(member(z,"MamFuncDat.txt")),sep="\t",encoding="latin1")
el=el[el.Scientific.notna()].copy();el["species"]=norm(el.Scientific);el=el.set_index("species")
req(el.index.is_unique,"Elton names")
cols=["Diet-"+s for s in ["Inv","Vend","Vect","Vfish","Vunk","Scav","Fruit","Nect","Seed","PlantO"]]
ev=el.loc[cn,cols].apply(pd.to_numeric,errors="coerce")
req(ev.notna().all().all() and ev.ge(0).all().all() and ev.sum(1).eq(100).all() and el.loc[cn,"Diet-Certainty"].eq("ABC").all(),"FD26 diet")
def dn(d):return d[np.triu_indices(len(d),1)].mean()
def distances(ns,full):
    d=cdist(F.loc[ns],F.loc[ns]);e=cdist(A.loc[ns],A.loc[ns])
    out={"F":d,"A":e}
    if full:
        v=np.sqrt(ev.loc[ns].to_numpy()/100)/np.sqrt(2)
        g=cdist(v,v)
        out["T"]=g;out["I3"]=(d/dn(d)+e/dn(e)+g/dn(g))/3
    else:out["I2"]=(d/dn(d)+e/dn(e))/2
    return out
cohorts={"FA164":(names,distances(names,False)),"FAT146":(cn,distances(cn,True))}
EX={"BDFFP","Makiling","Mocoa"}
regions={"Aargau":"Europe","Bavarian":"Europe","Thayatal":"Europe","Apennines":"Europe","Belarus_E1":"Europe","Greensboro":"North_America","Palanan":"Asia","Dzibilchaltun":"North_America"}
def prep(d):
    d=d.copy()
    if "condition" not in d:d["condition"]="pooled"
    d["total"]=d.low+d.high;d["region"]=d.forest.map(regions).fillna("South_America")
    req(np.isfinite(d[["low","high"]].to_numpy()).all() and np.all(d[["low","high"]].to_numpy()>=0),"counts")
    req(np.all(d[["low","high"]].to_numpy()==d[["low","high"]].to_numpy().astype(int)),"integer recorded events")
    return d
sources={"M1_acoustic":prep(f[f.method=="acoustic"]),"B4_capture":prep(c),"M1_capture_overlap_sensitivity":prep(f[f.method=="capture"])}
overlap=sources["B4_capture"].merge(sources["M1_capture_overlap_sensitivity"],on=["forest","condition","species"],suffixes=("_B4","_M1"))
req(len(overlap)==42 and (overlap.low_B4==overlap.low_M1).all() and (overlap.high_B4==overlap.high_M1).all(),"known source overlap")
rng=np.random.default_rng(20261230)
def perm(n):
    if n<=7:return np.asarray(list(itertools.permutations(range(n))),dtype=np.int16),"exact"
    return np.stack([rng.permutation(n) for _ in range(4999)]),"MC4999"
def score(D,q,perm_ix,kind):
    n=len(q);w=float(q.mean());v=float(((q-w)**2).mean());g=float(D.mean())
    if g<=1e-14:return None
    if w<=0 or w>=1:return 0.,0.,np.zeros(len(perm_ix)),g
    x=q-w
    den=n*n*w*(1-w)*g
    obs=float(-x@D@x/den)
    h=q/n;l=(1-q)/n
    direct=(g-h@D@h/w-l@D@l/(1-w))/g
    close(obs,direct)
    exp=v/((n-1)*w*(1-w))
    xp=x[perm_ix]
    d=-np.einsum("bi,ij,bj->b",xp,D,xp,optimize=True)/den
    req(np.min(d)>=-1e-9 and np.max(d)<=1+1e-9,"Rao range")
    if kind=="exact":close(float(d.mean()),exp)
    else:
        se=float(d.std(ddof=1)/np.sqrt(len(d)))
        req(abs(float(d.mean())-exp)<8*se+1e-10,"MC expectation check")
    return obs,exp,d,g
rows=[];support=[];paired=[]
for cohort,(ns,DD) in cohorts.items():
    lookup={s:i for i,s in enumerate(ns)}
    for src,d in sources.items():
        for cut,mn in [(5,3),(10,3),(5,4)]:
            for (forest,condition),full in d.groupby(["forest","condition"],sort=True):
                z=full[(~full.forest.isin(EX))&full.species.isin(ns)&(full.total>=cut)].sort_values("species").copy()
                n=len(z);ok=n>=mn and min(z.low.sum(),z.high.sum())>0
                support.append(dict(cohort=cohort,source=src,cut=cut,min_species=mn,forest=forest,condition=condition,region=full.region.iloc[0],original_rows=len(full),eligible_rows=n,admitted=bool(ok)))
                if not ok:continue
                ids=[lookup[x] for x in z.species];pp,kind=perm(n)
                for smoothing in [0.,.5]:
                    q=(z.high.to_numpy()+smoothing)/(z.total.to_numpy()+2*smoothing)
                    vals={}
                    for dom,d0 in DD.items():
                        D=d0[np.ix_(ids,ids)]
                        sc=score(D,q,pp,kind)
                        if sc is None:
                            rows.append(dict(cohort=cohort,source=src,cut=cut,min_species=mn,forest=forest,condition=condition,region=full.region.iloc[0],smoothing=smoothing,domain=dom,n=n,records=int(z.total.sum()),gamma=0.,observed=np.nan,null_expected=np.nan,excess_pp=np.nan,null_q05=np.nan,null_q95=np.nan,upper_tail=np.nan,null_type=kind,permutations=len(pp),q_mean=float(q.mean()),q_var=float(q.var())))
                            continue
                        ob,ex,v,g=sc;vals[dom]=(ob,ex,v)
                        rows.append(dict(cohort=cohort,source=src,cut=cut,min_species=mn,forest=forest,condition=condition,region=full.region.iloc[0],smoothing=smoothing,domain=dom,n=n,records=int(z.total.sum()),gamma=g,observed=ob,null_expected=ex,excess_pp=100*(ob-ex),null_q05=float(np.quantile(v,.05)),null_q95=float(np.quantile(v,.95)),upper_tail=float((v>=ob-1e-12).mean()),null_type=kind,permutations=len(pp),q_mean=float(q.mean()),q_var=float(q.var())))
                    req("F" in vals and "A" in vals,"matched F A")
                    close(vals["F"][1],vals["A"][1])
                    delta=vals["A"][0]-vals["F"][0]
                    null=vals["A"][2]-vals["F"][2]
                    paired.append(dict(cohort=cohort,source=src,cut=cut,min_species=mn,forest=forest,condition=condition,region=full.region.iloc[0],smoothing=smoothing,n=n,records=int(z.total.sum()),A_minus_F_pp=100*delta,expected_pp=0.,null_q05_pp=float(100*np.quantile(null,.05)),null_q95_pp=float(100*np.quantile(null,.95)),upper_tail=float((null>=delta-1e-12).mean())))
R=pd.DataFrame(rows);P2=pd.DataFrame(paired);S=pd.DataFrame(support)
R.to_csv(O/"panel_scores.csv",index=False);P2.to_csv(O/"paired_domains.csv",index=False);S.to_csv(O/"support.csv",index=False)
keys=["cohort","source","cut","min_species","smoothing","domain"]
FM=R.dropna(subset=["excess_pp"]).groupby(keys+["forest"],as_index=False).agg(observed=("observed","mean"),null_expected=("null_expected","mean"),effect_pp=("excess_pp","mean"),panels=("condition","size"))
def aggregate(g):
    x=g.effect_pp.to_numpy();n=len(x)
    loo=(x.sum()-x)/(n-1) if n>1 else np.array([np.nan])
    return dict(forests=n,panels=int(g.panels.sum()),effect_pp=float(x.mean()),positive_forests=int((x>1e-12).sum()),negative_forests=int((x< -1e-12).sum()),loo_min=float(loo.min()) if n>1 else None,loo_max=float(loo.max()) if n>1 else None)
summary=[]
for key,g in FM.groupby(keys,sort=True):
    summary.append(dict(zip(keys,key))|dict(mean_observed=float(g.observed.mean()),mean_null=float(g.null_expected.mean()))|aggregate(g))
k2=keys[:-1]
PM=P2.groupby(k2+["forest"],as_index=False).agg(effect_pp=("A_minus_F_pp","mean"),panels=("condition","size"))
for key,g in PM.groupby(k2,sort=True):
    summary.append(dict(zip(k2,key))|dict(domain="A_minus_F",mean_observed=None,mean_null=0.)|aggregate(g))
SM=pd.DataFrame(summary);SM.to_csv(O/"summary.csv",index=False);FM.to_csv(O/"forest_scores.csv",index=False)
for s,rows0,forests0 in [("M1_acoustic",33,5),("B4_capture",49,8)]:
    z=R.query("cohort=='FA164' and source==@s and cut==5 and min_species==3 and smoothing==0 and domain=='F'")
    req(z.n.sum()==rows0 and z.forest.nunique()==forests0,"FD21 primary cohort replay "+s)
def clean(d):return json.loads(d.to_json(orient="records"))
primary=SM.query("cut==5 and min_species==3 and source!='M1_capture_overlap_sensitivity'")
sens=SM.query("source!='M1_capture_overlap_sensitivity'")
receipt=dict(status="COMPLETE_RECORDED_ASSIGNMENT_DIAGNOSTIC_NO_CALIBRATION",source_overlap_rows=len(overlap),source_hashes=PINS,checks=checks,max_numeric_error=err,panel_rows=len(R),paired_rows=len(P2),summary_rows=len(SM),primary=clean(primary),sensitivity=clean(sens),limits="Previously used archived surveys; conditional equal-species record proportions; no independent survey, q fit, disturbance response, detection correction, or ecological calibration.")
(O/"result.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
print("FD31B_RESULT "+json.dumps(receipt,allow_nan=False),flush=True)
