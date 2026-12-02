"""V72 fixed-roster trait diagnostic of mapped variance saturation, no use data."""
import hashlib,io,json,os,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.linalg import solve

OUT=Path("v72_output");OUT.mkdir(exist_ok=True)
R={"status":"START","design":"06655020dd2a617aea66835975f822484fffe239","scope":"mapped environmental exposure and nominal traits, not realized vertical use"}
REGS=["North_America","East_Asia","South_America","Africa"]
def save():
    (OUT/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V72_STAGE",R["status"],flush=True)
def need(x,msg):
    if not x:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def get(url,cap,headers=None):
    with requests.get(url,headers=headers,stream=True,timeout=(20,90)) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c);need(len(b)<=cap,"download cap")
    return bytes(b)
def artifact(i,h):
    b=get(f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip",8*1024**2,{"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
    need(sha(b)==h,"archive hash")
    z=zipfile.ZipFile(io.BytesIO(b));need(z.testzip() is None,"archive CRC")
    return z
def weights(d,mult=None):
    # Optional whole-genus multiplicity preserving the repeated regional species rows.
    m=np.ones(len(d)) if mult is None else np.asarray(mult,float)
    f=d[["region","family","genus"]].copy();f["m"]=m;f=f[f.m>0]
    ng=f.groupby(["region","family"]).genus.transform("nunique")
    nf=f.groupby("region").family.transform("nunique")
    ns=f.groupby(["region","family","genus"]).m.transform("sum")
    # Bootstrap genus multiplicity is applied at genus level; within-family normalize over multiplicities.
    gm=f.groupby(["region","family","genus"]).m.first().reset_index()
    gg=gm.groupby(["region","family"]).m.sum()
    denom=np.array([gg.loc[(r,a)] for r,a in zip(f.region,f.family)])
    w=np.zeros(len(d));w[f.index]=f.m.to_numpy()**2/(ns.to_numpy()*denom*nf.to_numpy()*f.region.nunique())
    need(abs(w.sum()-1)<1e-10,"weight sum")
    return w
def plain_weights(d):
    nf=d.groupby("region").family.transform("nunique")
    ng=d.groupby(["region","family"]).genus.transform("nunique")
    ns=d.groupby(["region","family","genus"]).species.transform("size")
    w=(1/(d.region.nunique()*nf*ng*ns)).to_numpy(float)
    need(np.allclose(w,weights(d)),"weight replay")
    return w
def support(d):
    return {r:{"rows":len(q),"species":q.species.nunique(),"genera":q.genus.nunique(),"families":q.family.nunique(),"stratum":{str(k):int(v) for k,v in q.stratum.value_counts().items()},"aerial":int(q.aerial.sum()),"other":int((1-q.aerial).sum())} for r,q in d.groupby("region")}
def gates(d):
    s=support(d)
    general=len(d)>=80 and all(r in s and s[r]["species"]>=15 and s[r]["genera"]>=5 for r in REGS)
    ns=d.groupby("aerial").genus.nunique()
    st=general and len(ns)==2 and ns.min()>=5 and sum(v["aerial"]>=3 and v["other"]>=3 for v in s.values())>=3
    vv=d.groupby("genus")[["plant","vertebrate","invertebrate"]].nunique()
    dv=int((vv>1).any(axis=1).sum())
    return {"rows":len(d),"genera":d.genus.nunique(),"regions":s,"general":bool(general),"stratum":bool(st),"diet":bool(general and dv>=5),"diet_variable_genera":dv,"class_genera":{str(k):int(v) for k,v in ns.items()}}
def normalized(s):return s.str.strip().str.casefold().str.replace(r"\s+","_",regex=True)
def read_inputs():
    v=artifact(15596155258,"e752d04f05e187ec392ca411b4fdb579cf4b746fca5bb233025cec70ff83de24")
    b=v.read("species_reference.csv");need(sha(b)=="f1fee6208f841e084392b40b7f06deb4b0e7a03952c5382749b1fe6bfe287406","V71 table hash")
    need(sha(v.read("receipt.json"))=="63665fb8db6b58fea12b951032b28959db8c44f12d9ee70c84bb77671a64ef69","V71 receipt")
    d=pd.read_csv(io.BytesIO(b))
    need(len(d)==940 and not d.duplicated(["region","species","design","reference"]).any(),"V71 unique roster")
    err=max(float(np.max(abs(d.eta_O-d.O_F_corrected/d.O_D))),float(np.max(abs(d.eta_G-d.G_F_corrected/d.G_D))),float(np.max(abs(d.eta_delta-(d.eta_O-d.eta_G)))),float(np.max(abs(d.corrected_fine_delta-d.opportunity_contribution-d.saturation_contribution))))
    need(err<1e-10,"V71 identity")
    p=d[(d.design=="cell")&(d.reference=="primary")].reset_index(drop=True)
    need(len(p)==159 and p.species.nunique()==157,"V71 primary roster")
    expected={"North_America":1.113824,"East_Asia":.430148,"South_America":2.525683,"Africa":.163184}
    replay={r:float(100*(plain_weights(x.reset_index(drop=True))@x.eta_delta)) for r,x in p.groupby("region")}
    need(max(abs(replay[r]-expected[r]) for r in expected)<1e-5,"V71 regional mean replay")
    R["v71_replay"]={"identity_max_error":err,"region_eta_delta_pp":replay}
    m=get("https://raw.githubusercontent.com/MegaPast2Future/PHYLACINE_1.2/db6f0a5584ef5b0d899770d231476c6589cb16b8/Data/Ranges/Spatial_metadata.csv",8*1024**2)
    need(blob(m)=="f2538374945f602f7c148d1a534be491895cd6e1","range metadata blob")
    md=pd.read_csv(io.BytesIO(m));md=md[md["Order.1.2"]=="Chiroptera"].copy();md["species"]=normalized(md["Binomial.1.2"])
    need(not md.species.duplicated().any(),"range names")
    md["range_cells"]=pd.to_numeric(md["Number.Cells.Current.Range"],errors="coerce")
    md["source_family"]=md["Family.1.2"].str.strip().str.casefold()
    d=d.merge(md[["species","range_cells","source_family"]],on="species",how="left",validate="many_to_one")
    need(d.range_cells.gt(0).all() and (d.family==d.source_family).all(),"metadata joins")
    sources={}
    for name,ident,n,h in [("reported",27703263,1612538,"14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92"),("sources",27703260,3552819,"f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200")]:
        a=get(f"https://figshare.com/ndownloader/files/{ident}",n)
        need(len(a)==n and sha(a)==h,"COMBINE pinned file "+name)
        sources[name]=pd.read_csv(io.BytesIO(a),dtype=str,keep_default_na=False)
    R["source_pins"]={"COMBINE_reported":27703263,"COMBINE_sources":27703260,"V71":15596155258,"range_metadata_blob":blob(m)}
    key=["iucn2020_binomial","phylacine_binomial","order"]
    a=sources["reported"].set_index(key).sort_index();b=sources["sources"].set_index(key).sort_index()
    need(len(a)==len(b)==6263 and a.index.is_unique and b.index.is_unique and a.index.equals(b.index),"COMBINE row keys")
    a=a.reset_index();b=b.reset_index()
    z=normalized(a.phylacine_binomial);valid=(a.order.str.strip().str.casefold()=="chiroptera")&z.isin(p.species)
    amb=set(z[valid].value_counts().loc[lambda x:x!=1].index)
    uni=valid&~z.isin(amb);ok=uni.copy();nt=uni.copy()
    cols=["adult_mass_g","dphy_plant","dphy_vertebrate","dphy_invertebrate","foraging_stratum"]
    missing={"","na","n/a","nan","none","null","unknown","not recognised","not recognized","not available","-"}
    for k in cols:
        f=b[k].str.strip();ok&=~a[k].str.strip().str.casefold().isin(missing)&~f.str.casefold().isin(missing)&~f.str.contains("imput",case=False,regex=False)
        nt&=~f.str.contains("split from",case=False,regex=False)&~f.str.contains("imput",case=False,regex=False)
    mass=pd.to_numeric(a.adult_mass_g,errors="coerce")
    diet=a[cols[1:4]].apply(pd.to_numeric,errors="coerce")
    ok&=mass.gt(0)&np.isfinite(mass)&np.isfinite(diet).all(1)&diet.ge(0).all(1)&diet.le(100).all(1)&np.isclose(diet.sum(1),100)&a.foraging_stratum.isin(["A","Ar","G","S"])
    tr=pd.DataFrame({"species":z[ok],"mass_g":mass[ok],"plant":diet.iloc[:,0][ok]/100,"vertebrate":diet.iloc[:,1][ok]/100,"invertebrate":diet.iloc[:,2][ok]/100,"stratum":a.foraging_stratum[ok],"no_transfer":nt[ok]})
    tr["aerial"]=tr.stratum.eq("A").astype(int)
    need(not tr.species.duplicated().any(),"trait duplicates")
    R["mapping"]={"exact_unique_V71_species":int(uni.sum()),"ambiguous_names":sorted(amb),"strict_trait_species":len(tr),"no_transfer_species":int(tr.no_transfer.sum()),"missing_V71_species":sorted(set(p.species)-set(tr.species))}
    d=d.merge(tr,on="species",how="inner",validate="many_to_one")
    d["log_range"]=np.log(d.range_cells);d["log_mass"]=np.log(d.mass_g)
    w=artifact(15069663941,"fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09")
    members=[n for n in w.namelist() if Path(n).name=="primary_LSA_physical.csv"]
    need(len(members)==1,"wing member")
    raw=w.read(members[0]);need(sha(raw)=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b","wing hash")
    ww=pd.read_csv(io.BytesIO(raw));ww["species"]=normalized(ww["scientificName.iucn"])
    need(len(ww)==280 and ww.species.is_unique,"wing roster")
    ww=ww[["species","AR","WL_N_m2"]].copy()
    need(np.isfinite(ww[["AR","WL_N_m2"]]).all().all() and (ww[["AR","WL_N_m2"]]>0).all().all(),"wing values")
    ww["log_AR"]=np.log(ww.AR);ww["log_WL"]=np.log(ww.WL_N_m2)
    return d.merge(ww[["species","log_AR","log_WL"]],how="left",on="species",validate="many_to_one")
def score(d,models,split):
    d=d.reset_index(drop=True);Y=d.eta_delta.to_numpy()*100
    cats=pd.get_dummies(d[["region","family"]],dtype=float).to_numpy()
    X0=np.c_[d[["log_range","eta_G","D_O","D_G","log_mass"]].to_numpy(),cats]
    X={"B":X0,"BS":np.c_[X0,d.aerial],"BD":np.c_[X0,d[["plant","vertebrate"]]],"BSD":np.c_[X0,d[["plant","vertebrate","aerial"]]],"BW":np.c_[X0,d[["log_AR","log_WL"]]]}
    gs=sorted(d.genus.unique(),key=lambda x:(sha(x.encode()),x));gf={g:i%5 for i,g in enumerate(gs)}
    fold=d.genus.map(gf).to_numpy() if split=="genus" else d.region.to_numpy()
    pred=np.full((len(d),len(models)),np.nan);recs=[];maxerr=0.
    for k in sorted(set(fold)):
        te=fold==k;tr=~te
        x=d[tr].reset_index(drop=True);q=d[te].reset_index(drop=True)
        rec={"fold":str(k),"train_rows":len(x),"train_genera":x.genus.nunique(),"test_rows":len(q),"test_regions":q.region.nunique()}
        if len(x)<30 or x.genus.nunique()<10:
            rec["status"]="STOP";recs.append(rec);continue
        if split=="genus":need(set(x.genus).isdisjoint(q.genus),"genus leakage")
        else:need(set(x.region).isdisjoint(q.region),"region leakage")
        w=plain_weights(x);y=Y[tr];mu=w@y
        for j,name in enumerate(models):
            if name=="N":pred[te,j]=mu;continue
            a=X[name][tr].copy();b=X[name][te].copy();m=w@a;sd=np.sqrt(w@((a-m)**2));active=sd>1e-12;sd[~active]=1
            a=(a-m)/sd;b=(b-m)/sd;a[:,~active]=0;b[:,~active]=0
            H=a.T@(w[:,None]*a)+.1*np.eye(a.shape[1]);v=a.T@(w*(y-mu));co=solve(H,v,assume_a="pos")
            maxerr=max(maxerr,float(abs(H@co-v).max()));pred[te,j]=mu+b@co
        rec["status"]="SCORED";recs.append(rec)
    good=np.isfinite(pred).all(1);f=d[good].reset_index(drop=True);pred=pred[good];Y=Y[good]
    rr={"status":"SCORED" if good.all() else "SUPPORT_STOP","scored_rows":len(f),"folds":recs,"max_normal_equation_error":maxerr}
    if not len(f):return rr,None
    w=plain_weights(f);loss=(pred-Y[:,None])**2;mean=w@loss
    # Compute whole-genus bootstrap weights from group aggregates, preserving cross-region genus multiplicities.
    rng=np.random.default_rng(20261202);G=sorted(f.genus.unique());ix={g:i for i,g in enumerate(G)}
    draw=rng.multinomial(len(G),np.ones(len(G))/len(G),size=9999)
    Rg=sorted(f.region.unique());fgs=[];valid=np.ones(len(draw),bool);boot=np.zeros((len(draw),len(models)))
    for r in Rg:
        z=f[f.region==r];fams=sorted(z.family.unique());den=np.zeros(len(draw));acc=np.zeros_like(boot)
        for fam in fams:
            ids=z[z.family==fam].index
            a=pd.DataFrame(loss[ids],columns=models).assign(genus=f.loc[ids,"genus"].to_numpy()).groupby("genus").mean()
            m=draw[:,[ix[g] for g in a.index]];sm=m.sum(1);ok=sm>0
            v=np.zeros_like(boot);v[ok]=(m[ok]@a.to_numpy())/sm[ok,None]
            den+=ok;acc+=v
        ok=den>0;valid&=ok;boot[ok]+=acc[ok]/den[ok,None]/len(Rg)
    rr.update(mse=dict(zip(models,mean.tolist())),valid_bootstrap=int(valid.sum()),contrasts={})
    regmean={r:plain_weights(f[f.region==r].reset_index(drop=True))@loss[f.region==r] for r in Rg}
    for new,old in [("B","N"),("BS","B"),("BD","B"),("BSD","B"),("BSD","BD"),("BSD","BS"),("BSD","N"),("BD","N"),("BS","N"),("BW","B"),("BW","N")]:
        if new not in models or old not in models:continue
        i=models.index(new);j=models.index(old);delta=mean[j]-mean[i]
        rr["contrasts"][new+"-"+old]={"gain":float(delta),"relative_percent":float(100*delta/mean[j]) if mean[j]>0 else None,"conditional_genus95":np.quantile(boot[valid,j]-boot[valid,i],[.025,.975]).tolist(),"regional_gain":{r:float(v[j]-v[i]) for r,v in regmean.items()},"positive_regions":int(sum(v[j]>v[i] for v in regmean.values()))}
    rr["mse_by_region"]={r:dict(zip(models,v.tolist())) for r,v in regmean.items()}
    out=f[["region","species","family","genus","design","reference","no_transfer"]].copy();out["split"]=split;out["eta_delta_pp"]=Y
    for j,name in enumerate(models):out[name]=pred[:,j]
    return rr,out
def mixed(d):
    rows=[]
    for (r,f),q in d.groupby(["region","family"]):
        ns=q.groupby("aerial").genus.nunique().to_dict()
        rec={"region":r,"family":f,"class_genera":{str(k):v for k,v in ns.items()},"class_rows":{str(k):int(v) for k,v in q.aerial.value_counts().items()}}
        if len(ns)==2 and min(ns.values())>=2:
            u=q.groupby(["aerial","genus"]).eta_delta.mean().groupby("aerial").mean()*100
            rec["aerial_minus_other_pp"]=float(u[1]-u[0])
        rows.append(rec)
    return rows
def main():
    R["status"]="ACQUISITION";save();d=read_inputs()
    R["status"]="SUPPORT_AND_FIT";R["cohorts"]={};allpred=[];save()
    p=d[(d.design=="cell")&(d.reference=="primary")].copy()
    R["primary_support"]=gates(p)
    ww=p.dropna(subset=["log_AR","log_WL"])
    R["wing_support"]={"rows":len(ww),"genera":ww.genus.nunique(),"regions":{str(k):int(v) for k,v in ww.region.value_counts().items()}}
    for (des,ref),q0 in d.groupby(["design","reference"],sort=True):
        for cohort,q in [("reported",q0),("no_transfer",q0[q0.no_transfer])]:
            q=q.reset_index(drop=True);tag=f"{des}_{ref}_{cohort}";gate=gates(q)
            rec={"support":gate,"mixed_strata":mixed(q)}
            R["cohorts"][tag]=rec
            if not gate["general"]:
                rec["status"]="SUPPORT_STOP";continue
            mods=["N","B"]+(["BS"] if gate["stratum"] else [])+(["BD"] if gate["diet"] else [])+(["BSD"] if gate["stratum"] and gate["diet"] else [])
            if len(mods)<=2:rec["status"]="TRAIT_SUPPORT_STOP";continue
            rec["status"]="SCORED";rec["models"]=mods
            for split in ["genus","region"]:
                rec[split],out=score(q,mods,split)
                if out is not None:out["cohort"]=cohort;allpred.append(out)
            save()
    wgate=len(ww)>=60 and ww.genus.nunique()>=15 and sum(ww.region.value_counts()>=10)>=3
    R["wing_support"]["gate"]=bool(wgate)
    if wgate:
        R["wing_tests"]={}
        for split in ["genus","region"]:
            R["wing_tests"][split],out=score(ww,["N","B","BW"],split)
            if out is not None:out["cohort"]="wing";allpred.append(out)
    R["status"]="COMPLETE"
    if allpred:
        out=pd.concat(allpred,ignore_index=True);out.to_csv(OUT/"held_scores.csv",index=False)
    d.to_csv(OUT/"joined_exposure_traits.csv",index=False);save()
    compact={"status":R["status"],"mapping":R["mapping"],"primary_support":R["primary_support"],"wing_support":R["wing_support"],"primary":{k:v for k,v in R["cohorts"].items() if k.startswith("cell_primary")}}
    print("V72_FINAL="+json.dumps(compact,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,error=str(e)[:180]);save();raise
