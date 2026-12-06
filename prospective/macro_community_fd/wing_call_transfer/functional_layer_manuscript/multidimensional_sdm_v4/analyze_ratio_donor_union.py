"""MD4K fixed-test donor-union comparison using only dimensionless digit ratio."""
import sys,io,zipfile,hashlib,json,itertools
from pathlib import Path
import numpy as np
import pandas as pd
ctzip,oldzip,phzip,out=map(Path,sys.argv[1:5]);out.mkdir(parents=True,exist_ok=True)
base=Path(__file__).resolve().parent.parent/"all_pair_layer_transfer"
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def pin(p,h):
    assert gitsha(p.read_bytes())==h,(p,gitsha(p.read_bytes()),h)
    return p
def archive(p,h):
    assert sha(p.read_bytes())==h,(p,h,sha(p.read_bytes()))
    z=zipfile.ZipFile(p);assert z.testzip() is None;return z
with archive(ctzip,"65a79771c604491f18a251f7e6451ba0131c016bc57e354a9b67cc5984fff19f") as z:
    rec=json.loads(z.read("receipt.json"))
    for f in rec["files"]:
        b=z.read("source/"+f["name"]);assert sha(b)==f["sha256"] and gitsha(b)==f["git_blob"]
    with np.load(io.BytesIO(z.read("handwing.npz")),allow_pickle=False) as a:hand=a["values"];names=a["names"]
    ct=pd.read_csv(z.open("source/Bat_CT_process_list_Andrew_only_upload_copy.csv"))
    eco=pd.read_csv(z.open("source/Bat_eco_metadata.csv"))
assert hand.shape==(18,2,111) and len(set(names))==111
A=pd.DataFrame({"species":names,"D3":hand[11,1],"D5":hand[17,1]})
ct["species"]=ct.Genus+"_"+ct.Species;eco["species_eco"]=eco.Genus+"_"+eco.Species
m=ct.merge(eco[["Name","species_eco","Family"]].rename(columns={"Family":"family_eco"}),on="Name",how="left",validate="one_to_one")
A=A.merge(m,on="species",validate="one_to_one")
A=A.loc[A.species.eq(A.species_eco)&A.Family.eq(A.family_eco)].copy()
A["species"]=A.species.str.lower();assert len(A)==98 and A.species.is_unique
with archive(oldzip,"4a1667b6c5d2ea0d84623b981161dec8cf8e2b2eab15ca3327ed3784be9a5d1e") as z:
    old=json.loads(z.read("result.json"))
    T=pd.read_csv(z.open("ct_traits.csv")).set_index("species")
    oldfield=pd.read_csv(z.open("field_cohort.csv"))
    oldpairs=pd.read_csv(z.open("held_pairs.csv"))
    oldsupport=pd.read_csv(z.open("fold_support.csv"))
assert set(T.index)==set(A.species)
for c in ["D3","D5"]:assert abs(T[c]-A.set_index("species")[c]).max()<1e-9
assert not old["primary_gate"]
C=pd.read_csv(pin(base/"wing_convergence/castillo2020_table1_means.csv","dad26417db5402ef2dbfe41e6e4da4d38b3e62e6"))
assert len(C)==97 and C.species.is_unique
C=C.loc[C.flag.eq("ok")].set_index("species")
T["ratio"]=np.log(T.D3/T.D5);T["size"]=np.log(T.R)
C["ratio"]=np.log(C.LD3/C.LD5)
shared=set(C.index)&set(T.index);union=set(C.index)|set(T.index)
assert len(C)==88 and len(shared)==17 and len(union)==169
assert set(T.index[~T.novel])==shared
# A single dimensionless measured ratio per species; never pool FL and radius.
U=pd.Series({s:float(T.loc[s,"ratio"] if s in T.index else C.loc[s,"ratio"]) for s in sorted(union)},name="ratio")
assert np.isfinite(U).all()
F=pd.read_csv(pin(base/"field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"))
with np.load(pin(base/"node_ages.npz","f94a6f2547711512d8191e69861d331936bfc12a"),allow_pickle=False) as z:names=list(z["names"]);ages=z["ages_ma"]
assert len(ages)==20
K=pd.DataFrame((1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0),index=names,columns=names)
with archive(phzip,"fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09") as z:
    b=z.read("primary_LSA_physical.csv")
    assert sha(b)=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"
    ph=pd.read_csv(io.BytesIO(b))
mass_names=set(ph["scientificName.iucn"].str.lower().str.replace(" ","_",regex=False))
massp=oldpairs.query('scenario=="primary" and split=="genus" and model=="B" and kind!="shared"')
mass_support=int((massp.a.isin(mass_names)&massp.b.isin(mass_names)).sum());assert len(massp)==21 and mass_support==1
def supported(f):return f.loc[f.groupby(["forest","condition"]).species.transform("size")>=2].copy()
def census(cut,ct_elig,roster):
    f=F.loc[F.method.eq("capture")&F.forest.ne("PedrasGrandes")&F.tree_match&F.records.ge(cut)&
        F.species.eq(F.source_species)&F.species.isin(roster)&F.species.isin(names)].copy()
    assert np.isfinite(f[["low","high","records"]]).all().all() and (f[["low","high"]]>=0).all().all()
    assert f.records.eq(f.low+f.high).all() and not f.duplicated(["forest","condition","species"]).any()
    f["y"]=np.log((f.high+.5)/(f.low+.5));f["genus"]=f.species.str.split("_").str[0];f["novel"]=~f.species.isin(C.index)
    return supported(f)
def donors(f,te,forest,split):
    tr=f.loc[f.forest.ne(forest)].copy()
    if split!="forest":tr=tr.loc[~tr[split].isin(te[split])]
    tr=supported(tr)
    assert forest not in set(tr.forest)
    if split!="forest":assert set(tr[split]).isdisjoint(te[split])
    return tr
def valid(tr):return tr.forest.nunique()>=3 and tr.species.nunique()>=8 and tr.genus.nunique()>=3
def counts(tr):return {"rows":len(tr),"species":tr.species.nunique(),"forests":tr.forest.nunique(),"genera":tr.genus.nunique()}
audit={"fits":0,"ridge_max":0.,"kernel_max":0.,"old_predictions_max":0.,"old_loss_max":0.,"old_rows":0}
allpred=[];support=[];coef=[]
keycols=["forest","condition","species"]
def score(tag,split,forest,te,model,p):
    rows=[]
    for cond,g in te.groupby("condition"):
        for a,b in itertools.combinations(g.sort_values("species").itertuples(),2):
            y=float(b.y-a.y);yp=float(p[b.species]-p[a.species]);kind="novel_both" if a.novel and b.novel else "mixed" if a.novel or b.novel else "shared"
            rows.append({"scenario":tag,"split":split,"forest":forest,"condition":cond,"a":a.species,"b":b.species,"kind":kind,"model":model,
                         "observed":y,"predicted":yp,"ae":abs(y-yp),"rank":.5 if abs(y)<1e-10 or abs(yp)<1e-10 else float(y*yp>0)})
    allpred.extend(rows)
def run(tag,cut=5,adult=False,nonptero=False):
    elig=set(T.index)
    if adult:elig&=set(T.index[T.adult])
    if nonptero:elig&=set(T.index[T.Family.ne("Pteropodidae")])
    union_elig=elig|(set(C.index)-set(T.index))
    fc=census(cut,elig,elig);fu=census(cut,elig,union_elig)
    fo=census(cut,elig,set(C.index)&union_elig)
    assert set(map(tuple,fc[keycols].values))<=set(map(tuple,fu[keycols].values))
    if tag=="primary":
        cols=oldfield.columns.tolist()
        pd.testing.assert_frame_equal(fc[cols].sort_values(keycols).reset_index(drop=True),oldfield[cols].sort_values(keycols).reset_index(drop=True),check_dtype=False,atol=1e-12)
    spp=sorted(fu.species.unique());idx={s:i for i,s in enumerate(spp)}
    k=K.loc[spp,spp].values+1e-8*np.eye(len(spp));L=np.linalg.cholesky(k)
    audit["kernel_max"]=max(audit["kernel_max"],float(abs(L@L.T-k).max()))
    def fit(tr,te,ratio=None,size=False,scale_from=None,variant="normal"):
        # Train and test feature arrays are separate for source-priority sensitivity.
        x=[];testx=[];columns=[]
        if size:x.append(T.loc[tr.species,"size"].to_numpy());testx.append(T.loc[te.species,"size"].to_numpy());columns.append("size")
        trainmap=U.copy()
        if variant=="castillo_priority":
            for s in set(tr.species)&shared:trainmap.loc[s]=C.loc[s,"ratio"]
        if variant=="offset":
            so=sorted(set(tr.species)&shared)
            if len(so)<3:return None,None
            offset=float(np.median(T.loc[so,"ratio"]-C.loc[so,"ratio"]))
            for s in set(tr.species)-set(T.index):trainmap.loc[s]+=offset
        if ratio:
            x.append(trainmap.loc[tr.species].to_numpy());testx.append(T.loc[te.species,"ratio"].to_numpy());columns.append("ratio")
        unique=~tr.species.duplicated().to_numpy()
        if x:
            v=np.column_stack(x);vt=np.column_stack(testx);mu=v[unique].mean(0);sd=v[unique].std(0);sd[sd<1e-12]=1.
            if scale_from is not None:
                assert columns==["ratio"]
                u=T.loc[sorted(scale_from.species.unique()),"ratio"].to_numpy()
                mu=np.array([u.mean()]);sd=np.array([u.std() if u.std()>1e-12 else 1.])
            X=np.c_[L[[idx[s] for s in tr.species]],(v-mu)/sd]
            Xt=np.c_[L[[idx[s] for s in te.species]],(vt-mu)/sd]
        else:X=L[[idx[s] for s in tr.species]];Xt=L[[idx[s] for s in te.species]];sd=np.array([])
        # Index through position rather than inherited dataframe labels.
        tr=tr.reset_index(drop=True)
        xx=[];yy=[];ww=[]
        for f,fr in tr.groupby("forest"):
            for _,g in fr.groupby("condition"):
                q=X[g.index];y=g.y.to_numpy()
                xx.append(q-q.mean(0));yy.append(y-y.mean());w=len(tr)/(tr.forest.nunique()*fr.condition.nunique()*len(g));ww.extend([w]*len(g))
        Q=np.vstack(xx);y=np.concatenate(yy);w=np.array(ww);assert abs(w.sum()-len(tr))<1e-9
        I=np.eye(Q.shape[1]);b=np.linalg.solve(Q.T@(w[:,None]*Q)+I,Q.T@(w*y))
        b2=np.linalg.lstsq(np.vstack([Q*np.sqrt(w)[:,None],I]),np.r_[y*np.sqrt(w),np.zeros(len(b))],rcond=None)[0]
        audit["fits"]+=1;audit["ridge_max"]=max(audit["ridge_max"],float(abs(b-b2).max()))
        cf={c:float(b[len(spp)+i]/sd[i]) for i,c in enumerate(columns)}
        if ratio:
            trainr=trainmap.loc[sorted(tr.species.unique())];targ=T.loc[sorted(te.species.unique()),"ratio"]
            cf.update(train_min=float(trainr.min()),train_max=float(trainr.max()),test_outside=sorted(targ[(targ<trainr.min())|(targ>trainr.max())].index))
            if variant=="offset":cf.update(offset=offset,overlap=len(so))
        # Same species can occur in multiple conditions; prediction is species-constant.
        p=pd.Series(Xt@b,index=te.species)
        assert p.groupby(level=0).agg(lambda v:v.max()-v.min()).max()<1e-9
        return p.groupby(level=0).first().to_dict(),cf
    for split in ["forest","species","genus"]:
        for forest,te in fc.groupby("forest"):
            trc=donors(fc,te,forest,split);tru=donors(fu,te,forest,split);tro=donors(fo,te,forest,split)
            assert set(map(tuple,trc[keycols].values))<=set(map(tuple,tru[keycols].values))
            cs,us,os=valid(trc),valid(tru),valid(tro)
            row={"scenario":tag,"split":split,"forest":forest,"C":counts(trc),"U":counts(tru),"O":counts(tro),"C_valid":bool(cs),"U_valid":bool(us),"O_valid":bool(os),
                 "test_rows":len(te),"test_species":te.species.nunique()}
            support.append(row)
            # Reproduce MD4J support and its exact C-K, C-B, C-T outcomes.
            prev=oldsupport[(oldsupport.scenario==tag)&(oldsupport.split==split)&(oldsupport.forest==forest)]
            assert len(prev)==1 and bool(prev.admitted.iloc[0])==cs
            for key in ["rows","species","forests","genera"]:assert row["C"][key]==int(prev["train_"+key].iloc[0])
            specs=[]
            if cs:specs += [("C_K",trc,{}),("C_R",trc,{"ratio":True}),("C_B",trc,{"size":True}),("C_T",trc,{"ratio":True,"size":True})]
            if us:specs += [("U_K",tru,{}),("U_R",tru,{"ratio":True}),("U_priority",tru,{"ratio":True,"variant":"castillo_priority"}),
                            ("U_offset",tru,{"ratio":True,"variant":"offset"})]
            if us and cs:specs += [("U_fixedscale",tru,{"ratio":True,"scale_from":trc})]
            if os:specs += [("O_K",tro,{}),("O_R",tro,{"ratio":True})]
            for model,tr,kwargs in specs:
                p,c=fit(tr,te,**kwargs)
                if p is None:
                    row.setdefault("model_stops",[]).append(model);continue
                score(tag,split,forest,te,model,p)
                coef.append({"scenario":tag,"split":split,"forest":forest,"model":model,**c})
    return {"CT_rows":len(fc),"CT_species":fc.species.nunique(),"CT_forests":fc.forest.nunique(),
        "union_rows":len(fu),"union_species":fu.species.nunique(),"union_forests":fu.forest.nunique(),
        "added_field_species":sorted(set(fu.species)-set(fc.species))}
R={"status":"START","protocol":"d6e92dee5e1d7cd69004e6fbe28f409c30fea787","union_traits":len(U),"shared_traits":len(shared),
   "independent_mass_support":{"pairs":mass_support,"total":len(massp)},"scenarios":{},"no_calibration":True}
for tag,kw in [("primary",{}),("adults",{"adult":True}),("records10",{"cut":10}),("non_pteropodid",{"nonptero":True})]:
    R["scenarios"][tag]={"support":run(tag,**kw),"splits":{}}
P=pd.DataFrame(allpred);keys=["scenario","split","forest","condition","a","b","model"]
assert not P.duplicated(keys).any()
# Match previous archived exact predictions on all overlapping scenarios (new basis has same Gram matrix).
oldp=oldpairs[oldpairs.scenario.isin(R["scenarios"])&oldpairs.model.isin(["K","B","T"])].copy()
oldp.model="C_"+oldp.model
newp=P[P.model.isin(["C_K","C_B","C_T"])]
m=newp.merge(oldp,on=keys,validate="one_to_one",suffixes=("_new","_old"))
assert len(m)==len(oldp)==len(newp),(len(m),len(oldp),len(newp))
audit["old_rows"]=len(m);audit["old_predictions_max"]=float(abs(m.predicted_new-m.predicted_old).max())
audit["old_loss_max"]=float(abs(m.ae_new-m.ae_old).max())
assert max(audit["old_predictions_max"],audit["old_loss_max"],float(abs(m.observed_new-m.observed_old).max()))<1e-9
def metric(q,mods):
    key=["forest","condition","a","b"]
    # Exact common pair support for every requested model.
    p=q[q.model.isin(mods)].pivot(index=key,columns="model",values="ae").reindex(columns=mods).dropna()
    if p.empty:return {"forests":0,"pairs":0,"novel_species":0}
    rr=q[q.model.isin(mods)].pivot(index=key,columns="model",values="rank").reindex(index=p.index,columns=mods)
    assert rr.notna().all().all()
    d=p.groupby(level=[0,1]).mean().groupby(level=0).mean()
    rank=rr.groupby(level=[0,1]).mean().groupby(level=0).mean()
    a=set(p.index.get_level_values("a"));b=set(p.index.get_level_values("b"));nov=(a|b)-set(C.index)
    assert abs(q.observed-q.predicted).sub(q.ae).abs().max()<1e-10
    return {"forests":len(d),"pairs":len(p),"novel_species":len(nov),"novel_names":sorted(nov),"mae":d.mean().to_dict(),"rank":rank.mean().to_dict(),"forest_mae":d.to_dict("index")}
def contrast(m,new,old):
    if m["forests"]==0:return None
    d=pd.DataFrame(m["forest_mae"]).T
    delta=d[old]-d[new];loo=[float(delta.drop(f).mean()) for f in delta.index] if len(delta)>1 else []
    return {"gain":float(delta.mean()),"gain_pct":float(100*delta.mean()/d[old].mean()) if d[old].mean()>0 else None,
        "wins":int((delta>1e-12).sum()),"loo":[min(loo),max(loo)] if loo else None,"by_forest":delta.to_dict()}
def comparison(q,mods,comparisons):
    m=metric(q,mods);m["contrasts"]={new+"-"+old:contrast(m,new,old) for new,old in comparisons}
    return m
def gate(m,keys):
    if m["forests"]<5 or m["novel_species"]<8:return False
    return bool(all((c:=m["contrasts"][k]) is not None and c["gain"]>0 and c["wins"]>m["forests"]/2 and c["loo"] and c["loo"][0]>0 for k in keys))
for (tag,split),g in P.groupby(["scenario","split"]):
    row={}
    for subset in ["all","novel_any","shared","mixed","novel_both"]:
        q=g if subset=="all" else g[g.kind.ne("shared")] if subset=="novel_any" else g[g.kind.eq(subset)]
        main=comparison(q,["C_K","C_R","C_B","C_T","U_K","U_R"],
            [("U_R","U_K"),("U_R","C_R"),("U_K","C_K"),("C_R","C_K"),("U_R","C_B"),("U_R","C_T")])
        main["gate"]=gate(main,["U_R-U_K","U_R-C_R"])
        if main["forests"]:
            main["difference_in_ratio_increment"]=float(main["contrasts"]["U_R-U_K"]["gain"]-main["contrasts"]["C_R-C_K"]["gain"])
        extra=comparison(q,["U_K","U_R"],[("U_R","U_K")]);extra["gate"]=gate(extra,["U_R-U_K"])
        variants={}
        for model in ["U_priority","U_offset","U_fixedscale","O_R"]:
            base0="O_K" if model=="O_R" else "U_K"
            variants[model]=comparison(q,["C_R",base0,"U_R",model],[(model,base0),(model,"C_R"),(model,"U_R")])
        row[subset]={"common":main,"union_all":extra,"variants":variants}
    R["scenarios"][tag]["splits"][split]=row
    if split=="genus":
        print("MD4K",tag,json.dumps(row["novel_any"],allow_nan=False),flush=True)
primary=R["scenarios"]["primary"]["splits"]["genus"]["novel_any"]["common"]
assert (primary["forests"],primary["pairs"],primary["novel_species"])==(5,21,8)
R["primary_gate"]=primary["gate"]
R["status"]="DONOR_AUGMENTATION_COMPLETE";R["audit"]=audit;R["support"]=support
U.rename("log_D3_D5").to_frame().assign(source=["CT" if s in T.index else "Castillo" for s in U.index],
    has_both=[s in shared for s in U.index]).rename_axis("species").reset_index().to_csv(out/"integrated_digit_ratio.csv",index=False)
P.to_csv(out/"held_pairs.csv",index=False);pd.json_normalize(support).to_csv(out/"fold_support.csv",index=False)
(out/"coefficients.json").write_text(json.dumps(coef,indent=2,allow_nan=False)+"\n")
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
assert max(audit["ridge_max"],audit["kernel_max"])<1e-9
print("MD4K_COMPLETE",json.dumps({"gate":R["primary_gate"],"audit":audit},allow_nan=False))
