"""V47 fixed search-phase call uncertainty test and corrected SONOZOTZ context census."""
from pathlib import Path
from collections import Counter,defaultdict
import hashlib,io,json,re
import numpy as np,pandas as pd
import macro_fd_v46_search_phase_archive as v
OUT=Path("macro_fd_v47_result.json")
TRAITS=["CallDuration","FreqMaxPwr"]
SEED=20261130
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V47_STAGE",o["status"],flush=True)
def load(label,o,sha):
    rid,fn,md=v.SOURCES[label];r={};o.setdefault("sources",{})[label]=r
    j=json.loads(v.fetch(f"https://zenodo.org/api/records/{rid}",4*1024**2,r.setdefault("catalog",{})))
    assert int(j["id"])==rid
    f=[x for x in j["files"] if x["key"]==fn];assert len(f)==1;f=f[0]
    assert f["checksum"]=="md5:"+md
    b=v.fetch(f["links"].get("content") or f["links"]["self"],25*1024**2,r.setdefault("file",{}))
    assert len(b)==f["size"] and hashlib.md5(b).hexdigest()==md and hashlib.sha256(b).hexdigest()==sha
    return pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
def context_audit(book):
    d=book.parse("Metadata",dtype=str,keep_default_na=False)
    f=v.names(d);assert len(d)==2323 and f["individual"] and f["recording"]
    x=pd.DataFrame({k:v.text(d[c]) for k,c in f.items() if c is not None})
    sp=x.species.map(v.norm);g=x.genus.map(v.norm)
    binom=sp.str.fullmatch(r"[a-z][a-z-]+_[a-z][a-z-]+") & sp.str.split("_").str[0].eq(g)
    epithet=sp.str.fullmatch(r"[a-z][a-z-]+") & g.str.fullmatch(r"[a-z][a-z-]+")&~sp.isin(["sp","spp","cf","aff","unknown","indet"])
    x["species_key"]=np.where(binom,sp,np.where(epithet,g+"_"+sp,""))
    ok=x.species_key.ne("")&~v.missing(x.individual)&~v.missing(x.recording)
    x=x.loc[ok].copy();x["ctx"]=x.environment.str.casefold().str.strip()
    badid=set(x.groupby("individual").species_key.nunique().loc[lambda z:z>1].index)
    badrec=set(x.loc[x.recording.duplicated(keep=False),"recording"])
    x=x.loc[~x.individual.isin(badid)&~x.recording.isin(badrec)].copy()
    keys=["individual","species_key","technique","date","month","year","state","municipality","locality"]
    z=x.loc[~x[keys].apply(v.missing).any(axis=1)]
    pairs={}
    for a,b in [("open","closed"),("open","edge"),("edge","closed"),("open","trail in close vegetation"),("open","trail with vegetation on the sides"),("edge","trail in close vegetation")]:
        groups=[h for _,h in z.groupby(keys) if {a,b}<=set(h.ctx)]
        pairs[a+"|"+b]={"contexts":len(groups),"individuals":len({h.individual.iloc[0] for h in groups}),"species":len({h.species_key.iloc[0] for h in groups})}
    h=pd.to_numeric(x.height.str.replace(",",".",regex=False),errors="coerce");valid=np.isfinite(h)&h.ge(0)&h.ne(9999)
    return {"rows":len(d),"species_field_binomial_matches_genus":int(binom.sum()),"species_field_epithet":int(epithet.sum()),"valid_records_before_collision_gate":int(ok.sum()),"conflicting_individual_ids":len(badid),"duplicate_recording_ids":len(badrec),"records":len(x),"individuals":int(x.individual.nunique()),"species":int(x.species_key.nunique()),"same_context_pairs":pairs,"height_9999":int(h.eq(9999).sum()),"height_valid_records":int(valid.sum()),"height_by_technique":[{"technique":k,"records":len(y),"valid_height":int(valid.loc[y.index].sum()),"height_quantiles":np.quantile(h.loc[y.index][valid.loc[y.index]],[0,.25,.5,.75,1]).tolist() if valid.loc[y.index].any() else None} for k,y in x.groupby("technique")],"technique_environment":[{"technique":k[0],"environment":k[1],"records":len(y),"individuals":int(y.individual.nunique())} for k,y in x.groupby(["technique","environment"])],"actual_call_measurements":False}
def prepare(d,drop):
    if drop:d=d.drop_duplicates().copy()
    else:d=d.copy()
    d["filekey"]=list(zip(d.Owner,d.File))
    consistency=d.groupby("filekey")[["Spp","Genus","Family","Country"]].nunique(dropna=False)
    bad=set(consistency.index[(consistency>1).any(axis=1)]);d=d.loc[~d.filekey.isin(bad)].copy()
    for t in TRAITS:d[t]=pd.to_numeric(d[t],errors="coerce")
    a=d[TRAITS].to_numpy(float);ok=np.isfinite(a).all(1)&(a>0).all(1)
    d=d.loc[ok].copy();d[TRAITS]=np.log(d[TRAITS])
    d=d.loc[d.groupby("filekey").filekey.transform("size")>=2]
    n=d.groupby("Spp").filekey.nunique();sp=sorted(n[n>=8].index)
    return d.loc[d.Spp.isin(sp)].copy(),{"excluded_inconsistent_keys":len(bad),"nonpositive_nonfinite":int((~ok).sum()),"species_with_8_files":len(sp),"files_before_species_gate":int(d.filekey.nunique()),"range_on_log_scale":{k:[float(d[k].min()),float(d[k].max())] for k in TRAITS}}
def arrays(d):
    fs=[]
    for (sp,owner,f),h in d.groupby(["Spp","Owner","File"],sort=True):
        fs.append({"sp":sp,"owner":owner,"key":(owner,f),"x":h[TRAITS].to_numpy(float)})
    return fs
def moments(f):
    a=np.array([z["x"].mean(0) for z in f]);u=a.mean(0)
    second=np.mean([z["x"].T@z["x"]/len(z["x"]) for z in f],axis=0)
    return u,second-np.outer(u,u)
def part(fs,by_owner):
    s=defaultdict(list)
    for f in fs:s[f["sp"]].append(f)
    species_mean=[];within=[];between=[];owner=[];second=[]
    for key,f in sorted(s.items()):
        groups=defaultdict(list)
        for x in f:groups[x["owner"] if by_owner else "_"].append(x)
        om=[];wv=[];bv=[];sec=[]
        for g in groups.values():
            u,c=moments(g);om.append(u);sec.append(np.diag(c)+u*u)
            means=np.array([x["x"].mean(0) for x in g])
            wv.append(np.mean([x["x"].var(0) for x in g],axis=0))
            bv.append(means.var(0))
        om=np.array(om);species_mean.append(om.mean(0));within.append(np.mean(wv,0));between.append(np.mean(bv,0));owner.append(om.var(0));second.append(np.mean(sec,0))
    species_mean=np.array(species_mean)
    components=np.array([species_mean.var(0),np.mean(owner,0),np.mean(between,0),np.mean(within,0)])
    total=np.mean(second,axis=0)-species_mean.mean(0)**2
    assert np.max(abs(components.sum(0)-total))<1e-12
    return {"components":dict(zip(["species","owner_within_species","file_within_owner_or_species","within_file"],components.tolist())),"total":total.tolist(),"fraction":dict(zip(["species","owner_within_species","file_within_owner_or_species","within_file"],(components/total).tolist())),"species_log_sd_quantiles":np.quantile(np.array([np.sqrt(np.diag(moments(f)[1])) for f in s.values()]),[0,.25,.5,.75,1],axis=0).tolist()}
def density(x,u,C):
    sign,ld=np.linalg.slogdet(C);assert sign>0
    z=x-u
    return float(np.mean(-.5*(2*np.log(2*np.pi)+ld+np.einsum("ij,ij->i",z,np.linalg.solve(C,z.T).T))))
def test(fs,design):
    species=sorted(set(x["sp"] for x in fs));owners=sorted(set(x["owner"] for x in fs))
    groups=defaultdict(list)
    for f in fs:groups[f["sp"]].append(f)
    if design=="F":
        fold={}
        for g in groups.values():
            g=sorted(g,key=lambda z:hashlib.sha256(repr((SEED,z["key"])).encode()).hexdigest())
            fold.update({x["key"]:i%5 for i,x in enumerate(g)})
        splits=list(range(5));split=lambda x:fold[x["key"]]
    else:splits=owners;split=lambda x:x["owner"]
    scored=[]
    for k in splits:
        tr=[x for x in fs if split(x)!=k];te=[x for x in fs if split(x)==k]
        assert not {x["key"] for x in tr}&{x["key"] for x in te}
        if design=="O":assert not {x["owner"] for x in tr}&{x["owner"] for x in te}
        g=defaultdict(list);h=defaultdict(list)
        for x in tr:g[x["sp"]].append(x)
        for x in te:h[x["sp"]].append(x)
        ms={s:moments(x) for s,x in g.items() if len(x)>=5}
        if not ms:continue
        C=np.mean([v[1] for v in ms.values()],axis=0);ridge=.01*np.diag(np.diag(C))+1e-9*np.eye(2);C0=C+ridge
        for x in te:
            s=x["sp"]
            if s not in ms:continue
            if design=="O" and (len(h[s])<2 or len({z["owner"] for z in g[s]})<2):continue
            mu,c=ms[s];n=len(g[s]);alpha=n/(n+10)
            c1=alpha*c+(1-alpha)*C+ridge
            a=density(x["x"],mu,C0);b=density(x["x"],mu,c1)
            scored.append({"sp":s,"owner":x["owner"],"key":x["key"],"a":a,"b":b,"gain":b-a,"calls":len(x["x"])})
    d=pd.DataFrame(scored)
    if not len(d):return {"status":"SUPPORT_STOP","files":0}
    assert d.key.is_unique
    support={"files":len(d),"calls":int(d.calls.sum()),"species":int(d.sp.nunique()),"owners":int(d.owner.nunique()),"primary_file_fraction":len(d)/len(fs)}
    admit=(len(d)==len(fs) if design=="F" else support["species"]>=15 and support["owners"]>=5 and support["files"]>=100 and support["primary_file_fraction"]>=.5)
    def aggregate(t):
        if design=="O":return t.groupby(["sp","owner"])[["a","b","gain"]].mean().groupby("sp").mean()
        return t.groupby("sp")[["a","b","gain"]].mean()
    if not admit:return {"status":"SUPPORT_STOP",**support}
    per=aggregate(d);overall=per.mean()
    byown=d.groupby(["owner","sp"]).gain.mean().groupby("owner").mean()
    loo_sp=[float(per.drop(k).gain.mean()) for k in per.index]
    loo_own=[float(aggregate(d.loc[d.owner!=k]).gain.mean()) for k in byown.index]
    good=bool(overall.gain>0 and per.gain.gt(0).mean()>=.6 and min(loo_sp)>0 and (design!="O" or (byown.gt(0).mean()>=.6 and min(loo_own)>0)))
    return {"status":"SCORED",**support,"mean_log_score_M0":float(overall.a),"mean_log_score_M1":float(overall.b),"gain":float(overall.gain),"positive_species":int(per.gain.gt(0).sum()),"positive_owners":int(byown.gt(0).sum()),"species_gain_quantiles":np.quantile(per.gain,[0,.25,.5,.75,1]).tolist(),"leave_one_species_gain_range":[min(loo_sp),max(loo_sp)],"leave_one_owner_gain_range":[min(loo_own),max(loo_own)],"per_species_gain":per.gain.to_dict(),"pass":good}
def main():
    o={"status":"START","trait_order":TRAITS,"limits":["source recording labels not verified individual identities","no habitat or flight-height fields in 2016 table","no causal plasticity","recording owner is provenance grouping","two archives never joined"]}
    try:
        book=load("mexican_calls",o,"45b7ca5fd372d9ee5b5fab26e5f4668865ff1f581c5d69913e8a2b6a5c4d557b")
        d=book.parse("Classifier1",dtype=str,keep_default_na=False);assert len(d)==4685 and d.File.nunique()==1378 and d.Spp.nunique()==59 and d.duplicated().sum()==27
        assert all(d[k].str.strip().ne("").all() for k in ["Owner","File","Spp","Genus","Family"])
        o["census"]={"rows":len(d),"exact_duplicate_rows":int(d.duplicated().sum()),"files":int(d.File.nunique()),"owner_file_keys":int(d[["Owner","File"]].drop_duplicates().shape[0]),"owners":int(d.Owner.nunique()),"files_cross_fold":int(d.groupby(["Owner","File"]).Folds.nunique().gt(1).sum()),"labels_cross_genus":int(d.groupby("Spp").Genus.nunique().gt(1).sum()),"raw_quantiles":{k:np.quantile(pd.to_numeric(d[k],errors="raise"),[0,.01,.5,.99,1]).tolist() for k in TRAITS}}
        primary,info=prepare(d,True);fs=arrays(primary);o["primary_support"]={**info,"calls":len(primary),"files":len(fs),"owners":int(primary.Owner.nunique()),"species":int(primary.Spp.nunique())}
        if o["primary_support"]["species"]>=15:
            o["variance"]={"species_file":part(fs,False),"species_owner_file":part(fs,True)}
            o["tests"]={k:test(fs,k) for k in ["F","O"]}
            o["primary_pass"]=all(v.get("pass",False) for v in o["tests"].values())
            sens,_=prepare(d,False);keep=set(x["key"] for x in fs);sf=arrays(sens.loc[sens.filekey.isin(keep)])
            assert {x["key"] for x in sf}==keep
            o["duplicate_sensitivity"]={k:test(sf,k) for k in ["F","O"]}
        else:o["primary_pass"]=False
        o["status"]="CALL_ANALYSIS_COMPLETE";save(o)
        book2=load("sonozotz",o,"5c0c5e4015aa12441fb4127e96b27e2fa4e999c2f0ae2bff137184a443b89265")
        o["sonozotz_corrected"]=context_audit(book2)
        o["status"]="COMPLETE";save(o)
        print("V47_SUMMARY",json.dumps({k:o.get(k) for k in ["primary_support","census","variance","tests","primary_pass","duplicate_sensitivity","sonozotz_corrected"]},default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:200]
        save(o);raise
if __name__=="__main__":main()
