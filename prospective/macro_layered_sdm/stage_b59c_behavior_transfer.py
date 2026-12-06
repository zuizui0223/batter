"""B59C: frozen source-matched wing and acoustic-habitat transfer.
No height allocation, no old model refits, no pooled incompatible ecological labels.
"""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
receipts={};audits={}
def req(ok,m):
    if not bool(ok):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def norm(s):return "_".join(str(s).strip().casefold().replace("_"," ").split())
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a)))
def emit(k,x):print(k,json.dumps(x,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a)),flush=True)
def close(k,a,b,tol=1e-9):
    a,b=np.asarray(a,float),np.asarray(b,float);req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),k+" shape/NA")
    ok=np.isfinite(a);req(np.array_equal(ok,np.isfinite(b)),k+" finite")
    v=float(np.max(abs(a[ok]-b[ok]),initial=0));req(v<tol,k+" "+str(v));audits[k]=max(v,audits.get(k,0.))
def recover(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" SHA256")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");d={}
        for n in ns:
            h=[x for x in z.namelist() if x.endswith(n)];req(len(h)==1,n+" unique");d[n]=z.read(h[0])
    receipts[f]={"archive_sha256":pin,"members":{k:sha(v) for k,v in d.items()}}
    return d
def csv(b,**kw):
    try:return pd.read_csv(io.BytesIO(b),encoding="utf-8-sig",**kw)
    except UnicodeDecodeError:return pd.read_csv(io.BytesIO(b),encoding="cp1252",**kw)
E=recover("euro.zip","7c3c6a96ed9f918123cf29b534acbf670997b5dc539d9c738f124271fba72196",["euro_metadata.json","06_foraging_habitat.csv","Trait_description.csv","Taxon.csv"])
B=recover("b59b.zip","ec2c985b8be5770eca63b8be1548b4470f9f0707f470b275121ba2a263322f50",["schema_receipt.json"])
Y=recover("b58y.zip","8ad581051d914d8bee4a9705fd42013c59fae1b74fc3f64c63b7b561608cd196",["matched_source_catalogue.csv","result.json"])
T=recover("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","result.json"])
A=recover("afro_artifact.zip","1341e3f9c6a47673439d03f8e56251e41dac711e6de93a14464e4ed3b5c23240",["41975886_AfroBaT pre-imputation dataset.zip"])
R=recover("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz","source_mapping.csv"])
meta=json.loads(E["euro_metadata.json"]);req(meta["id"]==21777161 and meta["version"]==2,"EuroBaTrait exact version")
for k in ["06_foraging_habitat.csv","Trait_description.csv","Taxon.csv"]:
    q=[f for f in meta["files"] if f["name"]==k];req(len(q)==1,"official file "+k)
    req(len(E[k])==q[0]["size"] and hashlib.md5(E[k]).hexdigest()==q[0]["computed_md5"],"official MD5 "+k)
req(sha(E["06_foraging_habitat.csv"])=="ab7b4c67d7e4328e5ae4bf9ce2421b153fdd2894d5508dff9041aff4b32c3a61","habitat source")
H=csv(E["06_foraging_habitat.csv"],dtype=str,keep_default_na=False)
H["species"]=H.verbatimScientificName.map(norm)
H["source_row"]=np.arange(len(H))+2
D=csv(E["Trait_description.csv"],dtype=str,keep_default_na=False)
req(D.Name.is_unique,"trait definitions")
crit=sorted(x for x in D.Name if x.startswith("CriticalFeedingAreas"));req(len(crit)==10,"ten original labels")
axis0=["DeciduousForest","ConiferousForest","Cropland","Grassland"]
scales={x:[v+"Affinity"+x+"Scale" for v in axis0] for x in ["Small","Medium"]}
for k,t in scales.items():
    req(set(t)<=set(D.Name),"official affinity names")
    meter="50 m" if k=="Small" else "500 m"
    req(all(meter in D.set_index("Name").loc[v,"Definition"] for v in t),"metadata radius")
# Strict original expert rows only; all unknown/conflicting values remain missing.
def pivot_rows(rows,fields,values=None):
    ledger=[];out={}
    for s,a in rows.groupby("species"):
        vals=[]
        for k in fields:
            b=a[a.verbatimTraitName==k];raw=b.verbatimTraitValue.str.strip().tolist()
            if values is not None:
                valid=len(raw)>0 and len(set(raw))==1 and raw[0] in values
                value=values[raw[0]] if valid else np.nan
            else:
                x=pd.to_numeric(pd.Series(raw,dtype=str),errors="coerce").to_numpy(float)
                valid=len(x)==1 and np.isfinite(x).all()
                value=float(x[0]) if valid else np.nan
            ledger.append({"species":s,"trait":k,"valid":bool(valid),"rows":len(b),"literal_values":"|".join(raw),"source_rows":"|".join(b.source_row.astype(str))})
            vals.append(value)
        out[s]=vals
    return pd.DataFrame.from_dict(out,orient="index",columns=fields),ledger
expert_rows=H[H.verbatimTraitName.isin(crit)&H.verbatimTraitMethod.eq("Expert_evaluation")&~H.ShortReference.eq("Vigie-Chiro")].copy()
expert,ledger=pivot_rows(expert_rows,crit,{"Y":1.,"N":0.})
aff={}
for k,fields in scales.items():
    x=H[H.verbatimTraitName.isin(fields)&H.ShortReference.eq("Vigie-Chiro")&H.verbatimTraitMethod.eq("Modelling")&H.Area.eq("France")].copy()
    d,l=pivot_rows(x,fields);aff[k]=d;ledger.extend(l)
    req(len(d)==22 and d.notna().all(1).sum()==22,"exact 22 affinity taxa "+k)
pd.DataFrame(ledger).to_csv(OUT/"euro_trait_eligibility.csv",index=False)
H[H.verbatimTraitName.isin(crit+sum(scales.values(),[]))].to_csv(OUT/"euro_original_source_rows.csv",index=False)
# Original 264 wing roster and original source-backed coarse/mass ledger.
C=csv(Y["matched_source_catalogue.csv"],dtype=str,keep_default_na=False);req(len(C)==264 and C.species.is_unique,"B58Y exact ledger")
C=C.set_index("species").sort_index();names=C.index.to_numpy(str)
v=csv(T["fine_trait_mapping.csv"]).set_index("species").loc[names]
req(np.array_equal(C.family,v.family) and np.array_equal(C.genus,v.genus),"B57 taxonomy")
def num(col):return pd.to_numeric(C[col],errors="coerce").to_numpy(float)
close("AR source",num("AR"),v.AR);close("WL source",num("WL"),v.WL_N_m2)
wing=np.log(v[["AR","WL_N_m2"]].to_numpy(float));req(np.isfinite(wing).all(),"measured physical")
mass=num("log_mass_z");diet=np.column_stack([num(k) for k in ["diet_plant","diet_vertebrate","diet_invertebrate"]])
stratum=C.stratum.to_numpy(str);coarse=np.isin(stratum,["A","Ar","G","S"])&np.isfinite(diet).all(1)
req(coarse.sum()==234 and np.isfinite(mass).sum()==260,"B58Y source coverage")
close("diet simplex",diet[coarse].sum(1),np.ones(coarse.sum()))
strat=np.column_stack([stratum==k for k in ["A","Ar","G","S"]]).astype(float)
family=C.family.to_numpy(str);genus=C.genus.to_numpy(str)
fmat=np.column_stack([family==g for g in sorted(set(family))]).astype(float)
cm=np.column_stack([strat,diet])
# Replay B54's exact Afro source audit only.
raw=A["41975886_AfroBaT pre-imputation dataset.zip"];req(sha(raw)=="1635591523c08c3560bf5f2f81d0f7184c8ae7dcb54552601bbc709ae820e7d1","AfroBaT original")
(ROOT/"afro.zip").write_bytes(raw)
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as rr:allnames=rr["names"]
p=Path(__file__).with_name("stage_b54_afrobat_full_macro.py");b=p.read_bytes();req(blob(b)=="b105de586a20d079b7c0c518f53518ecab067fd6","B54 source parser")
s=b.decode().split("# Original AfroBaT archive and complete cross-table audit.",1)[1].split("# Source range and observed vegetation-profile alignment.",1)[0]
env={"root":ROOT,"Path":Path,"hashlib":hashlib,"io":io,"zipfile":zipfile,"np":np,"pd":pd,"sha":sha,"norm":norm,"names":allnames}
exec(compile(s,str(p),"exec"),env)
valid,ai,ar,labs=env["validname"],env["ai"],env["ref"],env["labels"]
a=csv(R["source_mapping.csv"],dtype={"species":str,"code":str},keep_default_na=False).set_index("species").loc[allnames]
req(np.array_equal(a.primary_match,valid["primary"]) and np.array_equal(a.strict_match,valid["strict"]),"Afro roster replay")
def afro(k,arm):
    x,c=labs[k];j=np.maximum(ai,0);ok=valid[arm]&c[j]
    z=np.full((len(allnames),x.shape[1]),np.nan);z[ok]=x[ai[ok]]
    return pd.DataFrame(z,index=allnames).reindex(names).to_numpy()
P={"expert":expert.reindex(names).to_numpy(float),"afro_method":afro("method","primary"),"afro_habitat":afro("habitat","primary"),
   "afro_method_strict":afro("method","strict"),"afro_habitat_strict":afro("habitat","strict")}
resp={k:v0.reindex(names).to_numpy(float) for k,v0 in aff.items()}
for k in ["afro_method","afro_habitat"]:
    req(np.array_equal(np.isfinite(P[k]).all(1),C[k+"_known"].eq("True").to_numpy()),"B58Y exact "+k)
base=coarse&np.isfinite(mass)
def finite(a):return np.isfinite(a).all(1)
def support(ix):
    ix=np.asarray(ix,int)
    return {"species":len(ix),"genera":len(set(genus[ix])),"families":len(set(family[ix])),
            "species_per_genus":{g:int((genus[ix]==g).sum()) for g in sorted(set(genus[ix]))}}
def within_info(ix,extra,y):
    ok=[]
    for g in sorted(set(genus[ix])):
        j=ix[genus[ix]==g]
        if len(j)<3 or np.max(np.ptp(extra[j],axis=0))<=1e-12:continue
        # A nonconstant outcome and extra profile on >=3 taxa supply >=3 pair distances.
        if np.max(np.ptp(y[j],axis=0))>1e-12:ok.append(g)
    return {"variable_genera_at_least3_species":ok,"count":len(ok),"within_genus_gate":len(ok)>=5}
src={"euro_habitat_rows":len(H),"expert_rows":len(expert_rows),"expert_complete_species":int(expert.notna().all(1).sum()),
     "expert_complete_wing":int(finite(P["expert"]).sum()),"expert_complete_baseline":int((base&finite(P["expert"])).sum()),
     "affinity_complete_original":{k:int(v0.notna().all(1).sum()) for k,v0 in aff.items()},
     "affinity_wing":{k:int(finite(v0).sum()) for k,v0 in resp.items()},
     "affinity_baseline":{k:int((base&finite(v0)).sum()) for k,v0 in resp.items()},
     "common_known":{k:int(finite(v0).sum()) for k,v0 in P.items()},
     "large_scale_forest_metadata_excluded":True,
     "Myotis_raw_access":"B59B HTTP401; no source values inferred"}
emit("B59C_SOURCE",src)
def weights(ix):
    g=genus[ix];u=np.unique(g);w=np.zeros(len(ix))
    for v0 in u:w[g==v0]=1/(len(u)*sum(g==v0))
    req(abs(w.sum()-1)<1e-10,"equal genus weights");return w
def fit(tr,te,cont,cat,extra,y,include_family=True):
    w=weights(tr);x=cont[tr];xx=cont[te];mu=w@x;sd=np.sqrt(w@((x-mu)**2));good=sd>1e-12
    xx0=(x[:,good]-mu[good])/sd[good];xx1=(xx[:,good]-mu[good])/sd[good]
    mu_y=w@y[tr];sy=np.sqrt(w@((y[tr]-mu_y)**2));req((sy>1e-12).all(),"outcome nonconstant in training")
    cat0=cat[tr];cat1=cat[te]
    F0=fmat[tr] if include_family else np.zeros((len(tr),0))
    F1=fmat[te] if include_family else np.zeros((len(te),0))
    X0=np.column_stack([np.ones(len(tr)),xx0,cat0,F0]);X1=np.column_stack([np.ones(len(te)),xx1,cat1,F1])
    p={}
    for nm,u0,u1 in [("baseline",X0,X1),("full",np.column_stack([X0,extra[tr]]),np.column_stack([X1,extra[te]]))]:
        # Original onehot and profile scales are kept. All except intercept penalized.
        reg=np.r_[0.,np.full(u0.shape[1]-1,.1)];yy=(y[tr]-mu_y)/sy
        beta=np.linalg.solve(u0.T@(w[:,None]*u0)+np.diag(reg),u0.T@(w[:,None]*yy))
        ref=np.linalg.lstsq(np.vstack([u0*np.sqrt(w[:,None]),np.diag(np.sqrt(reg))]),np.vstack([yy*np.sqrt(w[:,None]),np.zeros((len(reg),y.shape[1]))]),rcond=None)[0]
        close("ridge augmented least squares",beta,ref)
        p[nm]=(u1@beta)*sy+mu_y
    return p,sy
ARMS=[]
def arm(name,kind,key,outcome,scope,include_family=True,held="genus",same_scale=False):
    extra=P[key];y=wing if kind=="A" else resp[outcome];cont=mass[:,None] if kind=="A" else np.column_stack([mass,wing])
    ix=np.flatnonzero(base&finite(extra)&finite(y))
    if same_scale:ix=ix[finite(resp["Small"])[ix]&finite(resp["Medium"])[ix]]
    ns,ng,ts,tg,hg=(18,6,12,5,6) if kind=="A" else (12,5,8,4,5)
    inf=support(ix);labels=genus if held=="genus" else family;folds=[];support_ok=inf["species"]>=ns and inf["genera"]>=ng
    for g in sorted(set(labels[ix])):
        te=ix[labels[ix]==g];tr=ix[labels[ix]!=g]
        st=support(tr);extra_var=bool(len(tr) and np.max(np.ptp(extra[tr],axis=0))>1e-12)
        y_var=bool(len(tr) and np.min(np.ptp(y[tr],axis=0))>1e-12)
        ok=st["species"]>=ts and st["genera"]>=tg and extra_var and y_var
        req(not set(genus[tr])&set(genus[te]),"genus leakage")
        folds.append({"held":str(g),"train":st,"test":support(te),"eligible":bool(ok),"extra_nonconstant":extra_var,"outcome_nonconstant":y_var,
                      "train_species":names[tr].tolist(),"test_species":names[te].tolist()})
    seen={s for f in folds if f["eligible"] for s in f["test_species"]}
    done=np.array([i for i in ix if names[i] in seen],int)
    fg=len(set(genus[done]));coverage=len(done)/len(ix) if len(ix) else 0.
    ok=support_ok and fg>=hg and coverage>=.8 and (held=="genus" or sum(f["eligible"] for f in folds)>=2)
    info={"arm":name,"kind":kind,"predictor_source":key,"outcome":outcome,"support":inf,"held_unit":held,"include_family":include_family,
          "complete_both_scales":same_scale,"admitted":bool(ok),"eligible_held_genera":fg,"test_coverage":coverage,"folds":folds,
          "within_genus_support":within_info(ix,extra,y),"species":names[ix].tolist()}
    ARMS.append((info,ix,cont,cm,extra,y,labels))
arm("A_expert_wing","A","expert","wing","all")
arm("A_expert_wing_no_family","A","expert","wing","all",False)
arm("A_expert_wing_held_family","A","expert","wing","all",True,"family")
for key in ["expert","afro_method","afro_habitat","afro_method_strict","afro_habitat_strict"]:
    arm("B_"+key+"_50m","B",key,"Small","all")
    arm("B_"+key+"_50m_matched500","B",key,"Small","all",same_scale=True)
    arm("B_"+key+"_500m_matched50","B",key,"Medium","all",same_scale=True)
# Explicit scope/identity freeze before fitting.
plan={"stage":"B59C fixed support","source":src,"arms":{a[0]["arm"]:a[0] for a in ARMS}}
save(OUT/"support_plan.json",plan);emit("B59C_SUPPORT",{a[0]["arm"]:{k:v for k,v in a[0].items() if k not in ["folds","species"]} for a in ARMS})
result={"stage":"B59C","source_receipts":receipts,"source":src,"arms":{},"source_overlap":{},"height_calibrated":False}
predrows=[]
for info,ix,cont,cat,extra,y,labels in ARMS:
    name=info["arm"];ans={"support":info,"status":"SUPPORT_STOP"}
    if info["admitted"]:
        rr=[]
        for fold in info["folds"]:
            if not fold["eligible"]:continue
            g=fold["held"];te=ix[labels[ix]==g];tr=ix[labels[ix]!=g]
            pr,sy=fit(tr,te,cont,cat,extra,y,info["include_family"])
            for k,i in enumerate(te):
                row={"arm":name,"held":g,"genus":str(genus[i]),"species":str(names[i]),"observed":y[i].tolist(),"baseline":pr["baseline"][k].tolist(),"full":pr["full"][k].tolist(),"train_sd":sy.tolist()}
                for key in ["baseline","full"]:
                    err=(y[i]-pr[key][k])**2
                    row[key+"_std_mse"]=float(np.mean(err/sy**2));row[key+"_axis_std_mse"]=(err/sy**2).tolist();row[key+"_raw_mse"]=err.tolist()
                rr.append(row)
        # One unique prediction per evaluated species, even in held-family arm.
        req(len({r["species"] for r in rr})==len(rr),"held identities")
        heldix=np.array([np.flatnonzero(names==r["species"])[0] for r in rr]);w=weights(heldix)
        a0=np.array([r["baseline_axis_std_mse"] for r in rr]);a1=np.array([r["full_axis_std_mse"] for r in rr])
        loss0=w@a0;loss1=w@a1;g0=float(loss0.mean()-loss1.mean())
        genloss={g:float((a0[genus[heldix]==g]-a1[genus[heldix]==g]).mean()) for g in sorted(set(genus[heldix]))}
        req(abs(g0-np.mean(list(genloss.values())))<1e-10,"equal held genus identity")
        pos=sum(v>0 for v in genloss.values());axis_pos=int((loss0>loss1).sum())
        passed=g0>0 and pos>=2*len(genloss)/3 and axis_pos>=(2 if info["kind"]=="A" else 3)
        ans.update(status="COMPUTED",screen_pass=bool(passed),baseline_mse=float(loss0.mean()),full_mse=float(loss1.mean()),gain=g0,
                   percent_gain=float(100*g0/loss0.mean()),axis_baseline=loss0.tolist(),axis_full=loss1.tolist(),
                   raw_axis_baseline=(w@np.array([r["baseline_raw_mse"] for r in rr])).tolist(),
                   raw_axis_full=(w@np.array([r["full_raw_mse"] for r in rr])).tolist(),
                   positive_held_genera=pos,held_genera=len(genloss),genus_gains=genloss,
                   omit_one_genus_range=[float(min((sum(genloss.values())-v)/(len(genloss)-1) for v in genloss.values())),float(max((sum(genloss.values())-v)/(len(genloss)-1) for v in genloss.values()))])
        predrows.extend(rr)
    result["arms"][name]=ans;emit("B59C_ARM", {k:v for k,v in {"name":name,**ans}.items() if k!="support"});save(OUT/"result.json",result)
# Cross-source overlap and distinct ecological constructs, no direct concordance claim.
def cor(x,y,w):
    x=x-w@x;y=y-w@y;den=np.sqrt((w@(x*x))*(w@(y*y)))
    return float(w@(x*y)/den) if den>1e-12 else None
for key in ["afro_method","afro_habitat"]:
    ex=np.flatnonzero(finite(P["expert"])&finite(P[key]))
    fo=np.flatnonzero(finite(resp["Small"])&finite(P[key]))
    info={"expert_overlap_wing":support(ex),"affinity_overlap_wing":support(fo),"affinity_baseline_overlap":support(fo[base[fo]])}
    if key=="afro_habitat" and len(fo):
        # Original documented order: clutter/edge/open, verify B54 labels through its fixed parser.
        a=P[key][fo,2]-P[key][fo,0];b=resp["Small"][fo,:2].mean(1)-resp["Small"][fo,2:].mean(1)
        info["descriptive_open_clutter_vs_forest_open_activity_r"]=cor(a,b,weights(fo))
    result["source_overlap"][key]=info
pd.DataFrame(predrows).to_csv(OUT/"held_species_predictions.csv",index=False)
tab=pd.DataFrame({"species":names,"family":family,"genus":genus,"coarse_known":coarse,"mass_known":np.isfinite(mass)})
for k,v0 in P.items():
    tab[k+"_complete"]=finite(v0)
    for j in range(v0.shape[1]):tab[k+"_"+str(j)]=v0[:,j]
for k,v0 in resp.items():
    tab[k+"_complete"]=finite(v0)
    for j,c in enumerate(axis0):tab[k+"_"+c]=v0[:,j]
tab.to_csv(OUT/"source_matched_species.csv",index=False)
result["audits"]=audits
result["limitations"]="Expert habitat labels are not feeding methods. Acoustic habitat coefficients are modeled activity responses, not direct feeding or height observations. No cross-region causal claim, no p-values or prior refits."
save(OUT/"result.json",result);emit("B59C_OVERLAP",result["source_overlap"]);emit("B59C_AUDIT",audits);print("B59C_DONE",flush=True)
