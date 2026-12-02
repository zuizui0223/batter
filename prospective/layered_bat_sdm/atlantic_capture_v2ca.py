"""V2C — survey capture composition, not occupancy or an extrapolated SDM."""
import csv,hashlib,io,json,re,zipfile
from collections import Counter
from pathlib import Path
import numpy as np,pandas as pd,requests
from affine import Affine
from pyproj import Transformer
from scipy.optimize import minimize
from scipy.special import expit,logit
OUT=Path("layered_v2ca");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"78b7fa5a9bf503ade3223b1d99f0c60470e1f53f","doi":"10.1002/ecy.2007","scope":"historical survey capture composition versus modern structural context; not occupancy"}
REF="a626237ba85b74c09c871df98cbe44fac2fef754"
BASE=f"https://raw.githubusercontent.com/LEEClab/Atlantic_series/{REF}/ATLANTIC_BATS/"
FILES={"capture":("DATASET/2018_02_d21/ATLANTIC_BATS_Capture.csv","ef1af2d4f2a3ead54bdef403c05eca6bd5fdb6b8"),"reference":("DATASET/2018_02_d21/ATLANTIC_BATS_Reference.csv","cee57b2287a1aabe8241f0c671de5ea76bd88524"),"site":("DATASET/2018_02_d21/ATLANTIC_BATS_Study_site.csv","b16f12a538ba92b8455905ab16a7a72f3f19a528"),"readme":("README.md","d05324b6894f47e5ff2a1cd345e3bdbf89cabddb"),"license":("LICENSE","94a9ed024d3859793618152ea559a168bbcbb5e2")}
CLIM=["bio1","bio4","bio5","bio6","bio12","bio15"]
STRUCT=["log1p_RH98","cover","log1p_PAI","lower_PAVD_fraction"]
def sha(b):return hashlib.sha256(b).hexdigest()
def ck(x,m):
    if not x:raise ValueError(m)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V2CA_STAGE",R["status"],flush=True)
def retrieve():
    data={};rec={}
    for k,(path,pin) in FILES.items():
        r=requests.get(BASE+path,timeout=(20,90));r.raise_for_status();b=r.content
        ck(len(b)<20_000_000 and hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()==pin,"source blob "+k)
        data[k]=b;rec[k]={"path":path,"git_blob":pin,"sha256":sha(b),"bytes":len(b)}
    ck(b"10.1002/ecy.2007" in data["readme"] and b"GENERAL PUBLIC LICENSE" in data["license"],"source documentation")
    R["sources"]=rec;return data
def table(b,key):
    for encoding in ["utf-8-sig","cp1252"]:
        try:text=b.decode(encoding);break
        except UnicodeDecodeError:continue
    else:raise ValueError("source encoding")
    rows=list(csv.reader(io.StringIO(text),strict=True))
    ck(len(rows)>1,"empty table")
    wrapped=len(rows[0])==1
    if wrapped:
        ck(all(len(r)==1 for r in rows),"mixed row wrappers")
        rows=[next(csv.reader([r[0]],strict=True)) for r in rows]
    header=rows.pop(0)
    ck(len(header)>1 and len(header)==len(set(header)) and all(len(r)==len(header) for r in rows),"CSV header/row widths "+key)
    R["sources"][key].update(rows=len(rows),columns=header,encoding=encoding,wrapped=wrapped)
    return pd.DataFrame(rows,columns=header)
def load_frame():
    raw=Path("v2a.zip").read_bytes();ck(sha(raw)=="f5ac8036b0a3a833ba8d03845b785931bfc83dca40de19c75772c23b509af00e","V2A archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"V2A CRC")
        b=z.read("receipt.json");ck(sha(b)=="4699af67dfd762903a681fa73477fca6d0733455640c0a60670ee0d9aa01823f","V2A receipt");r=json.loads(b)
        b=z.read("domain_predictors.csv");ck(sha(b)=="f4e6129eba2e1f44f43c2e85fbb4a02caa7bd0c9c82242fb1e6c41be5b1c1b9d","V2A predictors");d=pd.read_csv(io.BytesIO(b))
    ck(r["status"]=="COMPLETE_SUPPORT_ONLY" and len(r["v1"]["taxa"])==29 and len(d)==969 and d.cell.is_unique and d.valid_model.all(),"V2A frame")
    return r["v1"]["taxa"],d,Affine(*r["v1"]["affine"])
def num(x):
    return pd.to_numeric(pd.Series([x]),errors="coerce").iloc[0]
def prepare(data,focal,frame,T):
    sites=table(data["site"],"site");refs=table(data["reference"],"reference");counts=table(data["capture"],"capture")
    ck(set(["ID","Latitude","Longitude","Precision"])<=set(sites) and set(["ID","References"])<=set(refs),"site/ref schema")
    meta=["Community","Method","Strata_sampling","effort_straube_bianconi","Year_start","Year_finish"]
    ck(set(["ID","Species","Capture_number"]+meta)<=set(counts),"capture schema")
    tabs={"site":sites,"reference":refs,"capture":counts}
    keys={k:set(t.ID) for k,t in tabs.items()}
    common=set.intersection(*keys.values())
    missing={k:int(t.ID.str.strip().eq("").sum()) for k,t in tabs.items()}
    dups={k:sorted(t.loc[t.ID.duplicated(),"ID"].unique()) for k,t in tabs.items() if k!="capture"}
    R["key_census"]={"unique_ids":{k:len(x) for k,x in keys.items()},"missing_ids":missing,"duplicate_site_reference_ids":dups,"triple_intersection":len(common),"unmatched":{k:sorted(x-common) for k,x in keys.items()},"retained_fraction":{k:len(common)/len(x) if x else 0. for k,x in keys.items()},"capture_rows_excluded":int((~counts.ID.isin(common)).sum())}
    save()
    ck(len(sites)==len(refs)==205 and sites.ID.is_unique and refs.ID.is_unique and not any(missing.values()),"site/reference uniqueness and nonempty IDs")
    if min(R["key_census"]["retained_fraction"].values())<.90:
        R["status"]="KEY_SUPPORT_STOP";save();raise SystemExit(0)
    sites=sites[sites.ID.isin(common)].merge(refs.loc[refs.ID.isin(common),["ID","References"]],on="ID",validate="one_to_one").set_index("ID")
    ck(len(sites)==len(common),"exact intersection join")
    counts["name"]=counts.Species.str.strip().str.casefold().str.replace(r"[.\s]+","_",regex=True)
    exact=counts.name.str.fullmatch(r"[a-z]+_[a-z-]+") & ~counts.name.str.contains(r"_(?:sp|spp|cf|aff|indet)$",regex=True)
    counts["exact"]=exact;counts["n"]=pd.to_numeric(counts.Capture_number,errors="coerce")
    roster=set(counts.loc[exact,"name"]);R["source_inventory"]={"sites":len(sites),"capture_rows":len(counts),"exact_names":len(roster),"nonbinomial_rows":int((~exact).sum()),"nonbinomial_captures":float(counts.loc[~exact,"n"].sum()),"references":int(refs.References.nunique()),"precision":sites.Precision.value_counts().to_dict(),"method":counts.Method.value_counts().to_dict(),"strata":counts.Strata_sampling.value_counts().to_dict(),"community":counts.Community.value_counts().to_dict()}
    counts=counts[counts.ID.isin(common)].copy()
    ck(set(counts.ID)==set(sites.index),"capture intersection replay")
    projector=Transformer.from_crs(4326,6933,always_xy=True);lookup=frame.set_index("cell");rows=[];attr=Counter()
    for sid,g in counts.groupby("ID"):
        site=sites.loc[sid];reasons=[]
        m=g[meta].drop_duplicates()
        if len(m)!=1:reasons.append("varying_sampling_metadata")
        g2=g[g.exact]
        if g2.name.duplicated().any() or set(g2.name)!=roster:reasons.append("incomplete_or_duplicate_binomial_matrix")
        n=g2.n.to_numpy(float)
        if not np.isfinite(n).all() or (n<0).any() or not np.all(n==np.floor(n)) or n.sum()<=0:reasons.append("invalid_counts")
        if len(m)==1:
            a=m.iloc[0];e=num(a.effort_straube_bianconi);ys=num(a.Year_start);yf=num(a.Year_finish)
            if str(a.Community).strip().casefold()!="all":reasons.append("community_not_all")
            if str(a.Method).strip().casefold()!="mist nets":reasons.append("method_not_mist_nets")
            if str(a.Strata_sampling).strip().upper()!="U":reasons.append("stratum_not_U")
            if not np.isfinite(e) or e<=0:reasons.append("effort_missing")
            if not(np.isfinite(ys) and np.isfinite(yf) and 1900<=ys<=yf<=2016):reasons.append("survey_year")
        cite=re.sub(r"\s+"," ",str(site.References).strip().casefold())
        if not cite or cite in {"na","nan","none","unknown"}:reasons.append("reference_missing")
        if (re.search(r"\b(?:bernard|gregorin)\b",cite) and re.search(r"vertical|stratification|estratifica",cite)) or (re.search(r"\bbernard\b",cite) and "2001" in cite) or (re.search(r"\bgregorin\b",cite) and "2017" in cite):reasons.append("possible_V1_source_overlap")
        if site.Precision not in {"Precise","Not-Precise"}:reasons.append("precision_label")
        lat,lon=num(site.Latitude),num(site.Longitude);cell=None
        if not(np.isfinite(lat) and np.isfinite(lon) and -35<=lat<=25 and -110<=lon<=-34):reasons.append("coordinates")
        else:
            x,y=projector.transform(lon,lat);cc,rr=(~T)*(x,y);rr=int(np.floor(rr));cc=int(np.floor(cc))
            if 0<=rr<142 and 0<=cc<360:cell=rr*360+cc
            if cell not in lookup.index:reasons.append("outside_V1_forest")
        if reasons:
            attr.update(set(reasons));continue
        a=m.iloc[0];mapping=dict(zip(g2.name,g2.n))
        f=lookup.loc[cell];rows.append(dict(site=sid,cell=cell,block=f.block,source=sha(cite.encode()),precision=site.Precision,logeffort=float(np.log(e)),year=float((ys+yf)/2),total=float(n.sum()),**{k:float(f[k]) for k in CLIM+STRUCT},**{k:float(mapping[k]) if k in roster else np.nan for k in focal}))
    d=pd.DataFrame(rows)
    R["attrition"]={"reason_counts_nonexclusive":dict(attr),"admitted_any_precision":len(d),"admitted_precise":int((d.precision=="Precise").sum()) if len(d) else 0}
    return d,roster
def wt(d):
    n=d.cell.nunique()
    if n==0:return np.empty(0)
    return 1/(n*d.groupby("cell").cell.transform("size").to_numpy())
def foldmap(xs):
    return {k:i%4 for i,k in enumerate(sorted(set(xs),key=lambda s:(sha(str(s).encode()),str(s))))}
def train_gate(d,sp):
    p=d[d[sp]>0];o=d[d[sp]<d.total]
    return bool(p.cell.nunique()>=10 and p.block.nunique()>=3 and p.source.nunique()>=3 and o.cell.nunique()>=10)
def support(d,sp,roster):
    if sp not in roster or not len(d):return dict(species=sp,exact_roster=sp in roster,global_gate=False,admitted=False),{}
    p=d[d[sp]>0];o=d[d[sp]<d.total]
    nblock=int((p.groupby("block").cell.nunique()>=2).sum())
    gate=bool(p.cell.nunique()>=20 and nblock>=4 and p.source.nunique()>=5 and o.cell.nunique()>=15)
    w=wt(d);pos=d[sp].to_numpy()>0
    records={};folds={}
    for split in ["block","block_source"]:
        cases=[]
        for b in range(4):
            for s in ([None] if split=="block" else range(4)):
                tr=d.block_fold.ne(b).to_numpy();te=d.block_fold.eq(b).to_numpy()
                if s is not None:
                    tr&=d.source_fold.ne(s).to_numpy();te&=d.source_fold.eq(s).to_numpy()
                if te.any() and train_gate(d.loc[tr],sp):cases.append((tr,te))
        use=np.zeros(len(d),bool)
        for tr,te in cases:ck(not (use&te).any(),"fold overlap");use|=te
        cov=float(w[use].sum());pcov=float(w[use&pos].sum()/w[pos].sum()) if pos.any() else 0.
        records[split]={"site_weight_coverage":cov,"positive_weight_coverage":pcov,"supported_folds":len(cases)}
        folds[split]=cases
    admit=bool(gate and all(v["site_weight_coverage"]>=.8-1e-12 and v["positive_weight_coverage"]>=.8-1e-12 for v in records.values()))
    return dict(species=sp,exact_roster=True,positive_sites=len(p),positive_cells=p.cell.nunique(),positive_blocks_ge2=nblock,positive_references=p.source.nunique(),other_cells=o.cell.nunique(),global_gate=gate,validation=records,admitted=admit),folds
def fit(X,y,w,xt):
    m=w@X;sd=np.sqrt(w@((X-m)**2));sd=np.where(sd>1e-10,sd,1.)
    z=np.column_stack([np.ones(len(X)),(X-m)/sd]);zz=np.column_stack([np.ones(len(xt)),(xt-m)/sd])
    def fun(b):
        u=z@b;return float(w@(np.logaddexp(0,u)-y*u)+.05*(b[1:]@b[1:]))
    def jac(b):
        g=z.T@(w*(expit(z@b)-y));g[1:]+=.1*b[1:];return g
    init=np.r_[logit(np.clip(w@y,1e-8,1-1e-8)),np.zeros(X.shape[1])]
    r=minimize(fun,init,jac=jac,method="BFGS",options={"gtol":1e-9,"maxiter":500})
    ck(np.isfinite(r.x).all() and np.max(abs(jac(r.x)))<1e-6,"ridge convergence")
    return np.clip(expit(zz@r.x),1e-12,1-1e-12)
def loss(y,p):return y*np.log(p)+(1-y)*np.log1p(-p)
def boot(d,g,w):
    blocks=sorted(d.block.unique());num=[];den=[]
    for b in blocks:
        m=d.block.to_numpy()==b;num.append(float(w[m]@g[m]));den.append(float(w[m].sum()))
    rng=np.random.default_rng(20261202);draw=rng.multinomial(len(blocks),np.full(len(blocks),1/len(blocks)),size=1999)
    return np.quantile((draw@np.array(num))/(draw@np.array(den)),[.025,.975]).tolist()
def scores(d,sp,folds,tag):
    y=d[sp].to_numpy()/d.total.to_numpy();X=d[["logeffort","year"]+CLIM+STRUCT].to_numpy(float);ans={};allrows=[]
    for split,cases in folds.items():
        pred=np.full((len(d),4),np.nan)
        for tr,te in cases:
            w=wt(d.loc[tr]);pred[te,0]=np.clip(w@y[tr],1e-12,1-1e-12)
            for k,num in enumerate([2,8,12],1):pred[te,k]=fit(X[tr,:num],y[tr],w,X[te,:num])
        mask=np.isfinite(pred).all(1);dd=d.loc[mask].copy();w=wt(dd);l=loss(y[mask,None],pred[mask]);sc=w@l;gain=l[:,3]-l[:,2]
        directions={}
        for k in range(4):
            m=dd.block_fold.to_numpy()==k
            directions[str(k)]=float(w[m]@gain[m]/w[m].sum()) if m.any() else None
        ci=boot(dd,gain,w)
        ans[split]=dict(rows=len(dd),scores=dict(zip(["N","E","C","S"],sc.tolist())),S_C=float(sc[3]-sc[2]),C_E=float(sc[2]-sc[1]),S_N=float(sc[3]-sc[0]),S_C_interval=ci,held_block_fold_gain=directions,screen=bool(sc[3]>max(sc[2],sc[0]) and sum(x is not None and x>0 for x in directions.values())>=3 and ci[0]>0))
        # Release only block-level score aggregates, not site counts or locations.
        for b in sorted(dd.block.unique()):
            m=dd.block.to_numpy()==b
            allrows.append(dict(frame=tag,species=sp,split=split,block=b,weight=float(w[m].sum()),**{k:float(w[m]@l[m,j]) for j,k in enumerate(["N","E","C","S"])}))
    return ans,allrows
def main():
    R["status"]="SOURCE";save();data=retrieve();focal,frame,T=load_frame()
    R["status"]="ADMISSION";save();d,roster=prepare(data,focal,frame,T);save()
    allres={};export=[]
    for tag in ["precise","all_precision"]:
        q=(d[d.precision=="Precise"] if len(d) and tag=="precise" else d).copy().reset_index(drop=True)
        if len(q):
            q["block_fold"]=q.block.map(foldmap(q.block));q["source_fold"]=q.source.map(foldmap(q.source))
        infos={};model={};cases={}
        for sp in focal:infos[sp],cases[sp]=support(q,sp,roster)
        allres[tag]=dict(sites=len(q),cells=q.cell.nunique() if len(q) else 0,references=q.source.nunique() if len(q) else 0,blocks=q.block.nunique() if len(q) else 0,support=infos,models=model)
        R["results"]=allres;save()
        for sp,info in infos.items():
            if info["admitted"]:
                model[sp],rows=scores(q,sp,cases[sp],tag);export.extend(rows)
        save()
    p=allres["precise"]["models"];s=allres["all_precision"]["models"]
    R["promoted_structure_species"]=[sp for sp,a in p.items() if all(x["screen"] for x in a.values()) and sp in s and all(x["S_C"]>0 and x["S_N"]>0 for x in s[sp].values())]
    if export:pd.DataFrame(export).to_csv(OUT/"held_block_scores.csv",index=False)
    R["status"]="COMPLETE" if p else "SUPPORT_STOP";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200] if isinstance(e,ValueError) else None);save();raise
