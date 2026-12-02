"""V9: full V7 geographic graph, fixed V8 observation gates, shared region folds."""
import collections, hashlib, io, itertools, json, math, re, sys, zipfile
from pathlib import Path
from urllib.parse import quote
import duckdb
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
from scipy.optimize import minimize
from scipy.special import expit

ROOT=Path(__file__).resolve().parent
OUT=Path("overlap_v9_results");OUT.mkdir(exist_ok=True)
R={"status":"START","design":"b9bc2673fda184c582fc8f1f6de34455a45bbb57","source_doi":"10.15468/dl.8yrbe7","limits":["Exact-name provisional taxonomy, no inferred synonyms.","Source records not effort-calibrated occupancy or actual flight height.","Common mapped presence may encode original occurrence data.","Text flags are imperfect; missing context is unknown.","All coordinates and original texts retained only in ephemeral runner."]}
SEED=20261202
def sha(b):return hashlib.sha256(b).hexdigest()
def need(ok,msg):
    if not ok:raise ValueError(msg)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V9_STAGE",R["status"],flush=True)
def archive(path,digest):
    b=Path(path).read_bytes();need(sha(b)==digest,"archive mismatch "+str(path));z=zipfile.ZipFile(io.BytesIO(b));need(z.testzip() is None,"CRC mismatch");return z
def member(z,name,digest):
    b=z.read(name);need(sha(b)==digest,"member mismatch "+name);return b
def literal(x):return "'"+str(x).replace("'","''")+"'"
def intake():
    with archive("inputs/traits.zip","f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b") as z:
        b=member(z,"macro_fd_v55b_predictions.csv","f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf")
        td=pd.read_csv(io.BytesIO(b));td=td[(td.design=="primary24")&(td.cohort=="full")]
        names=sorted(td.species.unique())
        need(len(names)==122,"trait roster")
    with archive("inputs/gbif.zip","9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5") as z:
        inv=member(z,"object_inventory.json","14692b344c86a9f392f987924921d2c4cc723483a1669d808192d5003b0a3fae")
    obj=json.loads(inv);need(len(obj)==8 and sum(x["size"] for x in obj)==9077637625,"inventory")
    with archive("inputs/membership.zip","7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7") as z:
        b=member(z,"macro_fd_v51b_membership.npz","8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e")
        with np.load(io.BytesIO(b),allow_pickle=False) as a:M={k:a[k].copy() for k in a.files}
    with archive("inputs/availability.zip","d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1") as z:
        b=member(z,"macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f")
        with np.load(io.BytesIO(b),allow_pickle=False) as a:A={k:a[k].copy() for k in a.files}
    with archive("inputs/environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7") as z:
        b=member(z,"native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")
        with np.load(io.BytesIO(b),allow_pickle=False) as a:E={k:a[k].copy() for k in a.files}
    rc=np.c_[A["row"],A["col"]];rid=A["region"];grid=sha(np.c_[rc,rid].astype("<i4").tobytes())
    need(grid==str(M["grid_sha256"])=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","grid")
    need(all(np.array_equal(A[k],E[k]) for k in ["row","col","region","regions"]),"cache alignment")
    need(E["values"].shape==(167361,11) and np.isfinite(E["values"]).all(),"cache")
    need(set(names)<=set(M["names"]),"taxon support")
    ni=[list(M["names"]).index(n) for n in names]
    B=M["guard24"][ni]==1
    area=M["global_area_km2"][ni]
    sig=np.stack([B[:,rid==k].any(1) for k in range(6)],axis=1)@2**np.arange(6)
    C=B.astype(np.float32);inter=C@C.T;n=B.sum(1)
    J=inter/(n[:,None]+n[None,:]-inter)
    ar=np.maximum(area[:,None]/area[None,:],area[None,:]/area[:,None])
    rr=[]
    for i in range(len(names)):
        for j in range(i+1,len(names)):
            if sig[i]==sig[j] and ar[i,j]<=4 and J[i,j]>=.25:
                rr.append((names[i],names[j],float(J[i,j]),float(ar[i,j]),int(sig[i])))
    pairs=pd.DataFrame(rr,columns=["species1","species2","jaccard","area_ratio","signature"])
    p=OUT/"pairs.csv";pairs.to_csv(p,index=False,float_format="%.12g")
    need(len(pairs)==302 and len(set(pairs.species1)|set(pairs.species2))==105,"graph support")
    need(sha(p.read_bytes())=="69493767cfdd6b074a57acf29f3c43eb85d1e2974597d6fe4d03466a615c4c6d","graph hash")
    R["inputs"]={"inventory_sha256":sha(inv),"roster_sha256":sha(p.read_bytes()),"grid_sha256":grid,"species":len(names),"graph_edges":len(pairs),"graph_incident_species":105,"cells":len(rc)}
    return pairs,names,obj,M,A,E

def acquire(names,obj,A):
    R["status"]="VERIFY_ORIGINAL_OBJECTS";save()
    base="https://gbif-public-data.s3.us-east-1.amazonaws.com/"
    urls=[]
    for o in obj:
        u=base+quote(o["key"],safe="/=")
        h=requests.head(u,timeout=(15,40));h.raise_for_status()
        need(int(h.headers["Content-Length"])==o["size"] and h.headers["ETag"].strip('"')==o["etag"].strip('"'),"object inventory changed")
        urls.append(u)
    R["verified_original_objects"]=len(urls)
    con=duckdb.connect();con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
    cols={r[0].lower():r[0] for r in con.execute("DESCRIBE SELECT * FROM read_parquet("+literal(urls[0])+",hive_partitioning=false)").fetchall()}
    required=["gbifid","datasetkey","species","specieskey","order","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","eventdate","basisofrecord","occurrencestatus","hasgeospatialissues","license"]
    need(set(required)<=set(cols),"required source schema")
    c=lambda k:'"'+cols[k]+'"'
    sp="lower(trim(CAST("+c("species")+" AS VARCHAR)))"
    date="TRY_CAST("+c("eventdate")+" AS DATE)"
    basis="upper(replace(CAST("+c("basisofrecord")+" AS VARCHAR),' ','_'))"
    status="upper(replace(CAST("+c("occurrencestatus")+" AS VARCHAR),' ',''))"
    filters=[c("order")+"='Chiroptera'",sp+" IN ("+",".join(literal(n.replace("_"," ")) for n in names)+")",
        c("decimallatitude")+" BETWEEN -51.6 AND 51.6",c("decimallongitude")+" BETWEEN -180 AND 180",
        c("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 500",date+" BETWEEN DATE '2019-04-17' AND DATE '2023-03-16'",
        status+" IN ('PRESENT','DETECTED')",basis+" IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION')",
        "TRY_CAST("+c("hasgeospatialissues")+" AS BOOLEAN)=false",c("gbifid")+" IS NOT NULL",c("specieskey")+" IS NOT NULL",
        c("datasetkey")+" IS NOT NULL","CAST("+c("license")+" AS VARCHAR) IN ('CC0_1_0','CC_BY_4_0','CC_BY_NC_4_0')"]
    texts=[k for k in ["occurrenceremarks","behavior","habitat","locality","samplingprotocol","establishmentmeans"] if k in cols]
    need(len(texts)>0,"context fields missing")
    desc="lower(concat_ws(' ', "+", ".join("CAST("+c(k)+" AS VARCHAR)" for k in texts)+"))"
    pattern=r"\b(captive|captivity|zoo|rehabilitation|roost|roosting|roosts|hibernation|hibernaculum|hibernacula|bat box|batbox|maternity colony)\b"
    projection=", ".join([c("gbifid")+" AS id",sp+" AS species","CAST("+c("specieskey")+" AS VARCHAR) AS species_key",c("decimallongitude")+" AS lon",c("decimallatitude")+" AS lat","CAST("+c("datasetkey")+" AS VARCHAR) AS source","year("+date+") AS year","CAST("+c("license")+" AS VARCHAR) AS license","regexp_matches("+desc+","+literal(pattern)+") AS context_flag"])
    R["filters"]=filters;R["context_fields"]=texts;R["context_pattern"]=pattern;R["parts"]=[]
    ids=set();tax=collections.defaultdict(set);license=collections.Counter();rows=[]
    t=A["transform"];need(t[0]==12000 and t[4]==-12000 and t[1]==0 and t[3]==0,"transform")
    grid=np.full(tuple(A["shape"]),-1,np.int32);grid[A["row"],A["col"]]=np.arange(len(A["row"]))
    proj=Transformer.from_crs(4326,6933,always_xy=True)
    for i,u in enumerate(urls):
        R["status"]="SCAN_PART_"+str(i+1);save()
        sql="SELECT "+projection+" FROM read_parquet("+literal(u)+",hive_partitioning=false) WHERE "+" AND ".join(filters)
        d=con.execute(sql).fetchdf()
        need(len(d)<=3000000,"row cap")
        need(not d.id.duplicated().any() and not ids.intersection(d.id.tolist()),"duplicate GBIF IDs")
        ids.update(d.id.tolist())
        for s,k in zip(d.species,d.species_key):tax[str(s).replace(" ","_")].add(str(k))
        license.update({str(k):int(v) for k,v in d.license.value_counts().items()})
        n=len(d)
        x,y=proj.transform(d.lon.to_numpy(),d.lat.to_numpy())
        need(np.isfinite(x).all() and np.isfinite(y).all(),"projection")
        fx=(x-t[2])/12000;fy=(t[5]-y)/12000
        cc=np.floor(fx).astype(int);rr=np.floor(fy).astype(int)
        keep=(rr>=0)&(rr<A["shape"][0])&(cc>=0)&(cc<A["shape"][1]);cell=np.full(n,-1,np.int32);cell[keep]=grid[rr[keep],cc[keep]]
        margin=np.minimum(np.minimum(fx%1,1-fx%1),np.minimum(fy%1,1-fy%1))*12000
        d["cell"]=cell;d["strict"]=margin>=1000;d["species"]=d.species.str.replace(" ","_",regex=False)
        z=d[d.cell>=0][["species","species_key","source","year","cell","strict","context_flag"]].copy()
        z["context_flag"]=z.context_flag.fillna(False).astype(bool)
        a=z.groupby(list(z.columns),as_index=False).size().rename(columns={"size":"records"});rows.append(a)
        R["parts"].append({"index":i+1,"rows":n,"grid_records":int((cell>=0).sum()),"strict_grid_records":int(((cell>=0)&(margin>=1000)).sum()),"context_flagged":int(d.context_flag.fillna(False).sum())});save()
        del d,z
    D=pd.concat(rows,ignore_index=True);need(sum(license.values())==len(ids),"record reconciliation")
    conflicting={s:sorted(v) for s,v in tax.items() if len(v)!=1}
    keynames=collections.defaultdict(set)
    for s,ks in tax.items():
        for k in ks:keynames[k].add(s)
    for k,v in keynames.items():
        if len(v)>1:
            for s in v:conflicting[s]=sorted(tax[s])
    R["extraction"]={"raw_records":len(ids),"observed_names":len(tax),"license_counts":dict(license),"conflicting_names":conflicting,"missing_names":sorted(set(names)-set(tax)),"native_grid_records":int(D.records.sum()),"strict_native_grid_records":int(D.loc[D.strict,"records"].sum()),"context_flagged_grid_records":int(D.loc[D.context_flag,"records"].sum())}
    D=D[~D.species.isin(conflicting)].copy()
    R["status"]="EXTRACTED";save()
    return D

def support(D,pairs,M,A,guard,strict,context):
    q=D[(D.strict if strict else np.ones(len(D),bool))&(~D.context_flag if context else np.ones(len(D),bool))].copy()
    rc=np.c_[A["row"],A["col"]];q["region"]=A["regions"][A["region"][q.cell]]
    q["block"]=[str(int(a))+":"+str(int(b)) for a,b in rc[q.cell]//16]
    ni={s:i for i,s in enumerate(M["names"])};S=[];G={}
    for p,r in pairs.iterrows():
        x=q[q.species.isin([r.species1,r.species2])].copy()
        m=M[guard];x=x[(m[ni[r.species1],x.cell]==1)&(m[ni[r.species2],x.cell]==1)]
        for reg in A["regions"]:
            y=x[x.region==reg];groups=[]
            for (ds,yr,block),g in y.groupby(["source","year","block"],sort=True):
                a=set(g.loc[g.species==r.species1,"cell"]);b=set(g.loc[g.species==r.species2,"cell"])
                a=np.array(sorted(a-b),int);b=np.array(sorted(b-set(g.loc[g.species==r.species1,"cell"])),int)
                n=len(a)*len(b)
                if n==0:continue
                k=f"{p}|{reg}|{ds}|{yr}|{block}"
                rng=np.random.default_rng(SEED+int(sha(k.encode())[:8],16))
                ij=np.arange(n) if n<=128 else np.sort(rng.choice(n,128,replace=False))
                aa=a[ij//len(b)];bb=b[ij%len(b)]
                need(np.all(aa!=bb),"self pair")
                groups.append({"source":ds,"year":int(yr),"block":block,"group":sha(k.encode())[:16],"a":aa,"b":bb,"uncapped":n})
            nb=len({g["block"] for g in groups});nd=len({g["source"] for g in groups});nn=sum(len(g["a"]) for g in groups)
            pass_=nb>=6 and nd>=3 and len(groups)>=8 and nn>=30
            key=f"{p}|{reg}"
            S.append({"pair":int(p),"species1":r.species1,"species2":r.species2,"region":str(reg),"records":int(y.records.sum()),"cells1":int(y.loc[y.species==r.species1,"cell"].nunique()),"cells2":int(y.loc[y.species==r.species2,"cell"].nunique()),"groups":len(groups),"blocks":nb,"providers":nd,"comparisons":nn,"uncapped_comparisons":sum(g["uncapped"] for g in groups),"pass":pass_})
            if pass_:G[key]=groups
    return pd.DataFrame(S),G

def groupweights(groups):
    ng=collections.Counter(g["block"] for g in groups)
    return np.concatenate([np.full(len(g["a"]),1/(len(ng)*ng[g["block"]]*len(g["a"]))) for g in groups])
def fit(X,Y,w):
    scale=np.sqrt(w@(X*X));keep=scale>1e-12
    x=X[:,keep]/scale[keep];y=Y[:,keep]/scale[keep]
    def obj(b):
        z=x@b
        return np.dot(w,np.logaddexp(0,-z))+.05*np.dot(b,b),-x.T@(w*expit(-z))+.1*b
    opt=minimize(obj,np.zeros(x.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-9,"maxiter":2000})
    err=float(np.max(np.abs(obj(opt.x)[1]))) if len(opt.x) else 0.
    need(err<1e-5,"optimizer")
    return -np.logaddexp(0,-y@opt.x),err

def evaluate(key,groups,A,E,kind,bf,sf):
    rc=np.c_[A["row"],A["col"]];V=E["values"]
    def mat(gs):
        a=np.concatenate([g["a"] for g in gs]);b=np.concatenate([g["b"] for g in gs]);delta=V[a]-V[b]
        return np.c_[delta[:,2:],(rc[a]-rc[b])/40,delta[:,:2]]
    pred=[];folds=[]
    for b,s in (itertools.product(range(3),range(3)) if kind=="strict" else [(i,None) for i in range(3)]):
        tr=[g for g in groups if bf[g["block"]]!=b and (s is None or sf[g["source"]]!=s)]
        te=[g for g in groups if bf[g["block"]]==b and (s is None or sf[g["source"]]==s)]
        valid=bool(te and len(tr)>=4 and len({g["block"] for g in tr})>=2 and len({g["source"] for g in tr})>=2)
        folds.append({"block_fold":b,"source_fold":s,"train_groups":len(tr),"test_groups":len(te),"scored":valid})
        if not valid:continue
        need(not ({g["block"] for g in tr}&{g["block"] for g in te}),"block leak")
        if s is not None:need(not ({g["source"] for g in tr}&{g["source"] for g in te}),"provider leak")
        w=groupweights(tr);need(abs(w.sum()-1)<1e-10,"training weights")
        x=mat(tr);y=mat(te)
        B,e0=fit(x[:,:-2],y[:,:-2],w);H,e1=fit(x[:,:-1],y[:,:-1],w);V,e2=fit(x,y,w)
        off=0
        for g in te:
            n=len(g["a"]);sl=slice(off,off+n);off+=n
            pred.append({"pair_region":key,"group":g["group"],"block":g["block"],"source":g["source"],"comparisons":n,"N":-math.log(2),"B":float(B[sl].mean()),"H":float(H[sl].mean()),"V":float(V[sl].mean())})
        folds[-1]["max_gradient"]=max(e0,e1,e2)
    df=pd.DataFrame(pred)
    need(len(df)==0 or not df.group.duplicated().any(),"duplicate scored group")
    ng=collections.Counter(g["block"] for g in groups);original={g["group"]:1/(len(ng)*ng[g["block"]]) for g in groups}
    coverage=float(sum(original[g] for g in df.group)) if len(df) else 0.
    return df,{"coverage":coverage,"groups":len(df),"folds":folds}

def summarize(df):
    # Aggregate group -> block -> pair-region -> region, on identical scores.
    b=df.groupby(["region","pair_region","block"])[["N","B","H","V"]].mean().reset_index()
    p=b.groupby(["region","pair_region"])[["N","B","H","V"]].mean()
    reg=p.groupby("region").mean()
    z=reg.mean()
    gains=lambda x:np.stack([x[...,3]-x[...,2],x[...,3]-x[...,1],x[...,3]-x[...,0],x[...,2]-x[...,1]],axis=-1)
    cols=["V_H","V_B","V_N","H_B"]; rng=np.random.default_rng(SEED);boots=[]
    # Resample spatial blocks jointly across pair-regions within each region.
    for region,u in b.groupby("region"):
        bl=sorted(u.block.unique());ps=sorted(u.pair_region.unique());a=np.zeros((len(bl),len(ps),4));ok=np.zeros(a.shape[:2])
        bi={v:i for i,v in enumerate(bl)};pi={v:i for i,v in enumerate(ps)}
        for x in u.itertuples():
            a[bi[x.block],pi[x.pair_region]]=[x.N,x.B,x.H,x.V];ok[bi[x.block],pi[x.pair_region]]=1
        dr=rng.multinomial(len(bl),np.ones(len(bl))/len(bl),size=9999);den=dr@ok
        v=(dr@a.reshape(len(bl),-1)).reshape(9999,len(ps),4)/np.where(den>0,den,1)[:,:,None]
        v[(den==0).any(1)]=np.nan;boots.append(v.mean(1))
    bo=np.mean(boots,axis=0);bo=bo[np.isfinite(bo).all(1)]
    return {"scores":z.to_dict(),"gains":dict(zip(cols,gains(z.to_numpy()).tolist())),"pair_regions":len(p),"regions":len(reg),"positive_pair_regions":dict(zip(cols,(gains(p.to_numpy())>0).sum(0).tolist())),"region_scores":{str(k):v.to_dict() for k,v in reg.iterrows()},"pair_region_scores":{str(k):v.to_dict() for k,v in p.iterrows()},"bootstrap_valid":len(bo),"conditional_block_reference_95":dict(zip(cols,np.quantile(gains(bo),[.025,.975],axis=0).T.tolist())) if len(bo)>0 else None}

def main():
    pairs,names,obj,M,A,E=intake();D=acquire(names,obj,A)
    R["status"]="SUPPORT_CENSUS";save()
    specs=[("primary","guard24",True,True),("guard12","guard12",True,True),("center_only","guard24",False,True),("no_context_screen","guard24",True,False)]
    roster=[];R["analyses"]={}
    for tag,guard,strict,context in specs:
        s,g=support(D,pairs,M,A,guard,strict,context);s.insert(0,"design",tag);roster.append(s)
        R["analyses"][tag]={"eligible_pair_regions":len(g),"eligible_regions":int(s.loc[s["pass"],"region"].nunique()),"any_comparison_pair_regions":int((s.comparisons>0).sum()),"comparisons_all":int(s.comparisons.sum()),"comparisons_admitted":int(s.loc[s["pass"],"comparisons"].sum())}
        if tag=="primary":primary=g
    pd.concat(roster,ignore_index=True).to_csv(OUT/"support.csv",index=False)
    save()
    if not primary:R["status"]="SUPPORT_STOP";save();return
    R["status"]="FIT_PRIMARY";save()
    out=[];aud={};foldmap={}
    for reg in sorted({k.split("|")[1] for k in primary}):
        gs=[g for k,v in primary.items() if k.split("|")[1]==reg for g in v]
        blocks=sorted({g["block"] for g in gs},key=lambda x:sha(x.encode()))
        sources=sorted({g["source"] for g in gs},key=lambda x:sha(x.encode()))
        foldmap[reg]=({v:i%3 for i,v in enumerate(blocks)},{v:i%3 for i,v in enumerate(sources)})
    for key,gs in sorted(primary.items()):
        aud[key]={}
        for kind in ["block","strict"]:
            d,r=evaluate(key,gs,A,E,kind,*foldmap[key.split("|")[1]]);aud[key][kind]=r
            if len(d):d["design"]=kind;d["region"]=key.split("|")[1];out.append(d)
    R["primary_fold_audit"]=aud
    common=[k for k in aud if min(aud[k][x]["coverage"] for x in ["block","strict"])>=.7]
    R["scored_common_pair_regions"]=len(common);R["scored_common_regions"]=len({k.split("|")[1] for k in common})
    if not common:R["status"]="STRICT_SUPPORT_STOP";save();return
    d=pd.concat(out,ignore_index=True);d=d[d.pair_region.isin(common)]
    R["scores"]={x:summarize(d[d.design==x]) for x in ["block","strict"]}
    b=d.groupby(["design","region","pair_region","block"],as_index=False)[["N","B","H","V"]].mean();b["block"]=b.block.map(lambda x:sha(x.encode())[:16]);b.to_csv(OUT/"block_scores.csv",index=False)
    ids={int(k.split("|")[0]) for k in common}
    taxa=sorted(set(pairs.loc[list(ids),"species1"])|set(pairs.loc[list(ids),"species2"]))
    R["scored_unique_species"]=len(taxa)
    R["scored_pairs"]=[{"pair_region":k,"species1":pairs.loc[int(k.split("|")[0]),"species1"],"species2":pairs.loc[int(k.split("|")[0]),"species2"]} for k in common]
    def mean_scores(q):
        if not len(q):return None
        g=q.groupby(["region","pair_region","block"])[["N","B","H","V"]].mean().groupby(level=[0,1]).mean().groupby(level=0).mean().mean()
        return {"pair_regions":q.pair_region.nunique(),"regions":q.region.nunique(),"V_H":float(g.V-g.H),"V_B":float(g.V-g.B),"V_N":float(g.V-g.N)}
    R["deletion_diagnostics"]={}
    for tag in ["block","strict"]:
        q=d[d.design==tag]
        R["deletion_diagnostics"][tag]={
            "species":[{"species":s,"remaining":mean_scores(q[~q.pair_region.isin([k for k in common if s in (pairs.loc[int(k.split("|")[0]),"species1"],pairs.loc[int(k.split("|")[0]),"species2"])])])} for s in taxa],
            "provider":[{"source_hash":sha(s.encode())[:16],"remaining":mean_scores(q[q.source!=s])} for s in sorted(q.source.unique())]}
    broad=len(common)>=8 and R["scored_common_regions"]>=3 and len(taxa)>=8
    screen=broad and all(all(v["gains"][k]>0 for k in ["V_H","V_B","V_N"]) and v["positive_pair_regions"]["V_H"]>=math.ceil(2*len(common)/3) and v["conditional_block_reference_95"] is not None and v["conditional_block_reference_95"]["V_H"][0]>0 for v in R["scores"].values())
    R.update(status="COMPLETE_BROAD" if broad else "COMPLETE_LIMITED",broad_support=broad,primary_pass=screen);save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R.update(last_status=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,(ValueError,AssertionError)) else None);save();raise
