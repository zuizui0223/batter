"""V48 dispersion as a source-consistent additional predictor; exact archived response replay."""
from pathlib import Path
import ast,hashlib,io,json,os,re,subprocess,zipfile
import numpy as np,pandas as pd
from scipy.linalg import helmert,solve_triangular
from scipy.special import logsumexp
import macro_fd_v38_biotime_admission as b
OUT=Path("macro_fd_v48_result.json")
SCORES=Path("macro_fd_v48_scores.csv")
TMP=Path("v48_inputs")
ROOT=Path("eu_archive/prospective/macro_community_fd/european_response_partition")
PIN="61da38d460664f91c1e8e4fe0a2cabc2627d201c"
MIRROR="7aa15c40f90479818361ce6ffdb194dc65c11484"
NA_CODES={"Antpal":"Antrozous pallidus","Cortow":"Corynorhinus townsendii","Lasnoc":"Lasionycteris noctivagans","Lascin":"Lasiurus cinereus","Myovel":"Myotis velifer","Myovol":"Myotis volans","Myoyum":"Myotis yumanensis","Nychum":"Nycticeius humeralis","Tadbra":"Tadarida brasiliensis"}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V48_STAGE",o["status"],flush=True)
def sha(x):return hashlib.sha256(x).hexdigest()
def artifact(id,n,digest,o):
    r={};p=TMP/f"{id}.zip"
    b.public_get(f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{id}/zip",p,4*1024**2,r,n,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
    assert r["sha256"]==digest;z=zipfile.ZipFile(p);assert z.testzip() is None
    o.setdefault("artifact_receipts",{})[str(id)]=r;return z
def na_support(o):
    a=artifact(15331099137,4081,"6bf2db3e5870f979c85357ef322777def466ce85f6f0d58a41f899b22e15e63e",o)
    raw=a.read("macro_fd_v47_result.json");assert sha(raw)=="02eaea39ff6a3cc4f2f2ac23b261a8e6402b5ab72bee56a8e98e03fd44eb7d2d"
    v=json.loads(raw);sp=set(v["tests"]["F"]["per_species_gain"]);assert len(sp)==40
    z=artifact(15300625804,None,"2b1f48d279a1135d0ff69641fc8866a9db6c522488b59607e260a8715ff39e2c",o)
    # size is verified against ZIP SHA; receipt already includes byte count
    r=z.read("point.csv");assert sha(r)=="0ffa63d7e205d3a839cc0075ab80f24afce0376d376ce431c890b6be387f5631"
    names=set(pd.read_csv(io.BytesIO(r)).species)
    assert len(names)==19 and set(NA_CODES)<=sp and set(NA_CODES.values())<=names
    o["NA_support"]={"source_labels":len(sp),"response_species":len(names),"matched":NA_CODES,"species":len(NA_CODES),"genera":len({n.split()[0] for n in NA_CODES.values()}),"status":"SUPPORT_STOP","minimum_species":12,"mapping_source":"Zamora-Gutierrez et al. 2016 supplementary table S4; exact published names; no aliases"}
def pred_loader():
    # Reuse only the two numerical functions from the pinned prior NA script;
    # do not execute its top-level source acquisition or prior fits.
    src=(ROOT/"sensory_wing/na_sensory_fit.py").read_text()
    t=ast.parse(src)
    nodes=[x for x in t.body if isinstance(x,ast.FunctionDef) and x.name in ("nodes","pred")]
    assert len(nodes)==2
    scope={"np":np,"helmert":helmert,"solve_triangular":solve_triangular,"logsumexp":logsumexp}
    exec(compile(ast.Module(body=nodes,type_ignores=[]),"archived_na_pred.py","exec"),scope)
    return scope["pred"]
def scores(y,S,K,names,tab,models,predict):
    g=np.array([n.split()[0] for n in names]);ids=np.arange(len(y));rows=[];quad=0.
    for genus in sorted(set(g)):
        tr=ids[g!=genus];te=ids[g==genus]
        for m,cols in models.items():
            X=np.log(tab[cols].to_numpy(float)) if cols else np.empty((len(y),0))
            if m=="zero":obs=y[te]-y[tr].mean();p=np.zeros_like(obs)
            else:
                p,obs=predict(y,S,X,K,tr,te,(42,22));q,_=predict(y,S,X,K,tr,te,(63,33));quad=max(quad,float(np.max(abs(p-q))));p=q
            rows.extend({"model":m,"genus":genus,"species":names[i],"observed":float(v),"predicted":float(u),"squared_error":float((u-v)**2)} for i,u,v in zip(te,p,obs))
    d=pd.DataFrame(rows);p=d.groupby(["genus","model"]).squared_error.mean().unstack()
    assert p.shape==(7,len(models)) and quad<1e-4
    return d,p,quad
def main():
    o={"status":"START","stage":"V48 species recorded call dispersion and archived vegetation response","limits":["dispersion of recorded calls not individual plasticity","same response dataset not independent replication","no actual flight height or occupancy","NA matched support insufficient"]}
    TMP.mkdir(exist_ok=True)
    try:
        na_support(o);o["status"]="NA_SUPPORT_STOP";save(o)
        assert subprocess.check_output(["git","-C","eu_archive","rev-parse","HEAD"]).decode().strip()==PIN
        legacy=json.loads((ROOT/"sensory_wing/species_results/inputs.json").read_text())
        paths={"point":ROOT/"eu/results/point.csv","wing":ROOT/"traits/traits.csv","call":ROOT/"sensory_wing/free_flight.csv","tree":ROOT/"traits/phylo_covariance.npz","spatial":ROOT/"eu/results/spatial_covariance.csv","provider":ROOT/"eu/results/provider_covariance.csv"}
        assert {k:sha(p.read_bytes()) for k,p in paths.items()}==legacy["input_sha256"]
        o["response_input_hashes"]=legacy["input_sha256"]
        pt=pd.read_csv(paths["point"],dtype={"species_key":str});pt=pt.loc[pt.axis.str.lower()=="r50",["species_key","species","estimate"]].copy()
        w=pd.read_csv(paths["wing"],dtype={"species_key":str});old=pd.read_csv(paths["call"])
        pt=pt.merge(w[["species_key","species","AR","WL"]],on=["species_key","species"],validate="one_to_one").merge(old,on="species",validate="one_to_one")
        names=pt.species.tolist();assert len(names)==14 and len(set(names))==14 and len({n.split()[0] for n in names})==7
        y=pt.estimate.to_numpy();assert abs(y.mean())<1e-7
        with np.load(paths["tree"],allow_pickle=False) as z:
            idx=[list(z["species"]).index(n) for n in names];K=z["matrices"][:,idx,:][:,:,idx]
        assert K.shape==(20,14,14) and np.allclose(K,K.transpose(0,2,1)) and np.linalg.eigvalsh(K).min()>-1e-8
        r={};p=TMP/"acoustic_signature.csv"
        b.public_get(f"https://raw.githubusercontent.com/J4SJA/ClimBatsApp/{MIRROR}/data/Traits/acoustic_signature.csv",p,2*1024**2,r,410816)
        raw=p.read_bytes();assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="5d1a96325b433de5b714a8a149c4851ca8548a42"
        r["git_blob"]="5d1a96325b433de5b714a8a149c4851ca8548a42";o["acoustic_source"]=r
        a=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False,encoding="utf-8-sig")
        norm=lambda x:" ".join(x.replace("_"," ").split()).casefold()
        a["name"]=a.verbatimScientificName.map(norm)
        rows=[]
        for n in names:
            row={"species":n};nn=[]
            for label,trait,unit in [("peak","CallPeakFrequency","kHz"),("duration","CallDuration","ms")]:
                m=a.loc[(a.name==norm(n))&(a.verbatimTraitName==trait)&(a.verbatimTraitUnit==unit)&(a.verbatimTraitMethod=="free-flight")&(a.verbatimTraitValueType=="mean")&(a.ShortReference=="Vigie-Chiro")]
                assert len(m)==1,(n,trait,len(m))
                v=m.iloc[0];mean=float(v.verbatimTraitValue);sd=float(v.verbatimTraitValueSD);N=int(v.verbatimN1);assert mean>0 and sd>0 and N>=2 and v.verbatimN1Unit=="call"
                row.update({label+"_mean":mean,label+"_sd":sd,label+"_cv":sd/mean,label+"_calls":N});nn.append(N)
            assert nn[0]==nn[1];rows.append(row)
        tab=pt.merge(pd.DataFrame(rows),on="species",validate="one_to_one");assert tab.species.tolist()==names
        o["traits"]=tab[["species","peak_mean","peak_sd","peak_cv","peak_calls","duration_mean","duration_sd","duration_cv","duration_calls"]].to_dict("records")
        o["dispersion"]={"CV_ranges":{k:[float(tab[k].min()),float(tab[k].max())] for k in ["peak_cv","duration_cv"]},"mean_CV_log_correlation":np.corrcoef(np.log(tab[["peak_mean","duration_mean","peak_cv","duration_cv"]].to_numpy()).T).tolist(),"legacy_different_mean_species":tab.loc[~np.isclose(tab.peak_mean,tab.peak_khz)|~np.isclose(tab.duration_mean,tab.duration_ms),"species"].tolist()}
        o["status"]="TRAITS_VERIFIED";save(o)
        predict=pred_loader();models={"zero":[],"P":[],"W":["AR","WL"],"WA":["AR","WL","peak_mean","duration_mean"],"WAV":["AR","WL","peak_mean","duration_mean","peak_cv","duration_cv"],"WAV_duration":["AR","WL","peak_mean","duration_mean","duration_cv"]}
        replay_models={"P":[],"W":["AR","WL"],"WA":["AR","WL","peak_khz","duration_ms"]}
        prior={"spatial":{"P":.0074548517,"W":.00979365,"WA":.004028925},"provider":{"P":.00761301985,"W":.01020183,"WA":.004708029}}
        o["tests"]={};allrows=[]
        for kind in ["spatial","provider"]:
            frame=pd.read_csv(paths[kind],index_col=0);keys=["r50:"+k for k in pt.species_key];S=frame.loc[keys,keys].to_numpy();assert np.allclose(S,S.T)
            _,oldp,qd=scores(y,S,K,names,tab,replay_models,predict);replay=oldp.mean()
            err=max(abs(replay[k]-v) for k,v in prior[kind].items());assert err<1e-5,(kind,err)
            d,p,qd2=scores(y,S,K,names,tab,models,predict);d["covariance"]=kind;allrows.append(d)
            mean=p.mean();gain=p.WA-p.WAV;loo=[float(gain.drop(g).mean()) for g in gain.index]
            r={"legacy_replay":replay.to_dict(),"legacy_max_abs":float(err),"quadrature_max_abs":max(qd,qd2),"MSE":mean.to_dict(),"relative_gain_WAV":{k:float(1-mean.WAV/mean[k]) for k in ["WA","W","P","zero"]},"genus_MSE":p.to_dict(orient="index"),"positive_genera":int(gain.gt(0).sum()),"delete_one_genus_gain_range":[min(loo),max(loo)],"focus_excluded_scoring_gain":float(gain.drop(["Plecotus","Rhinolophus"]).mean()),"duration_only_relative_gain":float(1-mean.WAV_duration/mean.WA)}
            r["pass"]=bool(all(x>0 for x in r["relative_gain_WAV"].values()) and r["positive_genera"]>=5 and min(loo)>0)
            o["tests"][kind]=r
        pd.concat(allrows,ignore_index=True).to_csv(SCORES,index=False)
        o["primary_pass"]=all(x["pass"] for x in o["tests"].values())
        o["status"]="COMPLETE";save(o)
        print("V48_RESULT",json.dumps({"NA_support":o["NA_support"],"dispersion":o["dispersion"],"tests":o["tests"],"primary_pass":o["primary_pass"]}),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:200]
        save(o);raise
if __name__=="__main__":main()
