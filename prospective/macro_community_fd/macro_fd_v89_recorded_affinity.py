"""V89: mapped affinity in GBIF recorded-label configurations; no occupancy inference."""
import io,json,hashlib,zipfile,re,itertools
from pathlib import Path
from urllib.parse import quote
import duckdb,numpy as np,pandas as pd,requests
from pyproj import Transformer
OUT=Path("v89_recorded_affinity");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"3035ec2635f89350b223635949cb9d824e28b33e","scope":"conditional same-source-year recorded-label swaps, not actual occurrence/absence or independent map provenance"}
SOURCES={
 "membership":("membership.zip","7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7","macro_fd_v51b_membership.npz","8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e"),
 "availability":("availability.zip","d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1","macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"),
 "phylo":("phylo.zip","f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b","macro_fd_v55b_phylo.npz","d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69"),
 "snapshot":("snapshot.zip","9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5","object_inventory.json","14692b344c86a9f392f987924921d2c4cc723483a1669d808192d5003b0a3fae")}
OFFSETS=[(dr,dc) for k in [1,2,4,8,16,24] for dr,dc in [(0,k),(k,0),(k,k),(k,-k)]]
SETTINGS=[(g,k) for g in ["guard24","guard12"] for k in [40,80]]
MAINREG={"North_America","East_Asia","South_America","Africa"}
def sha(b):return hashlib.sha256(b).hexdigest()
def ck(a,m):
    if not a:raise ValueError(m)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V89_STAGE",R["status"],flush=True)
def archive(key):
    f,pin,n,m=SOURCES[key];b=Path(f).read_bytes();ck(sha(b)==pin,"archive "+key)
    z=zipfile.ZipFile(io.BytesIO(b));ck(z.testzip() is None,"CRC "+key);raw=z.read(n);ck(sha(raw)==m,"member "+key);return z,raw
def npdata(raw):
    with np.load(io.BytesIO(raw),allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}
def load():
    with archive("membership")[0] as z:
        raw=z.read("macro_fd_v51b_membership.npz");ck(sha(raw)==SOURCES["membership"][3],"membership pin");M=npdata(raw)
        b=z.read("macro_fd_v51b_support_result.json");ck(sha(b)=="c7f22c05567890f6a406355b19eff2beaa8f7a1503b95749d76bc7db075d536b","original support pin");prior=json.loads(b)
    z,b=archive("availability");A=npdata(b);z.close()
    z,b=archive("phylo");P=npdata(b);t=json.loads(z.read("macro_fd_v55b_result.json"))["tree_source"];z.close()
    ck(np.array_equal(M["names"],P["names"]) and len(M["names"])==160,"map/phylo names")
    K=P["cov"];ck(K.shape==(160,160) and np.allclose(K,K.T,atol=1e-12,rtol=0) and np.allclose(np.diag(K),1,atol=1e-12,rtol=0) and np.linalg.eigvalsh(K).min()>-1e-10,"phylo matrix")
    ck(t["indices_zero_based"]==list(range(25,1000,50)) and t["member_sha256"]=="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1","phylo provenance")
    ck(int(A["epsg"])==6933 and A["row"].shape==(167361,) and sha(np.c_[A["row"],A["col"],A["region"]].astype("<i4").tobytes())==str(M["grid_sha256"])=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","grid")
    ck(np.array_equal(A["shape"],[965,2881]) and A["transform"][0]==12000 and A["transform"][4]==-12000 and A["transform"][1]==A["transform"][3]==0,"affine")
    fam=prior["roster"]["family_by_species"];names=M["names"].tolist();ck(set(fam)==set(names) and len(set(fam.values()))==17 and len({x.split("_")[0] for x in names})==71,"taxonomy")
    checks=0
    for g,_ in SETTINGS[::2]:
        arr=M[g];ck(arr.shape==(160,167361) and set(np.unique(arr))=={-1,0,1},"membership states")
        for ri,region in enumerate(A["regions"]):
            d=arr[:,A["region"]==ri]
            for j,s in enumerate(names):
                expected=prior["geometry_audit"][s]["cell_membership_counts"][g[-2:]][region]
                ck({k:int((d[j]==v).sum()) for k,v in [("inside",1),("outside",-1),("ambiguous",0)]}==expected,"membership census");checks+=3
    R["maps"]={"names":160,"families":17,"genera":71,"cells":167361,"membership_checks":checks,"regions":{str(r):int((A["region"]==i).sum()) for i,r in enumerate(A["regions"])}}
    return M,A,np.array([fam[s] for s in names])
def lit(x):return "'"+str(x).replace("'","''")+"'"
def extract(M,A):
    z,b=archive("snapshot");objects=json.loads(b);z.close()
    ck(len(objects)==8 and sum(a["size"] for a in objects)==9077637625,"snapshot inventory")
    urls=[]
    for a in objects:
        u="https://gbif-public-data.s3.us-east-1.amazonaws.com/"+quote(a["key"],safe="/=")
        h=requests.head(u,timeout=(15,45));h.raise_for_status();ck(int(h.headers["Content-Length"])==a["size"] and h.headers["ETag"].strip('"')==a["etag"].strip('"'),"snapshot object identity");urls.append(u)
    R["snapshot"]={"doi":"10.15468/dl.8yrbe7","verified_objects":8,"inventory_sha256":SOURCES["snapshot"][3],"duckdb":duckdb.__version__,"partitions":[]};save()
    con=duckdb.connect();con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
    source=lambda u:"read_parquet("+lit(u)+",hive_partitioning=false)"
    cols={r[0].lower():r[0] for r in con.execute("DESCRIBE SELECT * FROM "+source(urls[0])).fetchall()}
    fields=["gbifid","datasetkey","species","specieskey","order","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","eventdate","basisofrecord","occurrencestatus","hasgeospatialissues","license","samplingprotocol","occurrenceremarks","behavior","establishmentmeans"]
    ck(set(fields)<=set(cols),"snapshot schema")
    C=lambda k:'"'+cols[k]+'"';date="TRY_CAST("+C("eventdate")+" AS DATE)"
    norm="lower(regexp_replace(trim("+C("species")+"), '[[:space:]]+', '_', 'g'))"
    b="upper(replace(CAST("+C("basisofrecord")+" AS VARCHAR),' ','_'))"
    status="upper(replace(CAST("+C("occurrencestatus")+" AS VARCHAR),' ',''))"
    lic="upper(replace(CAST("+C("license")+" AS VARCHAR),' ','_'))"
    filters=[C("order")+"='Chiroptera'",C("decimallatitude")+" BETWEEN -51.6 AND 51.6",C("decimallongitude")+" BETWEEN -180 AND 180",date+" BETWEEN DATE '2000-01-01' AND DATE '2023-03-16'",C("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 500",b+" IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION')",status+" IN ('PRESENT','DETECTED')","TRY_CAST("+C("hasgeospatialissues")+" AS BOOLEAN)=false",lic+" IN ('CC0_1_0','CC_BY_4_0','CC_BY_NC_4_0')",norm+" IN ("+",".join(map(lit,M["names"]))+")"]+[C(k)+" IS NOT NULL" for k in ["gbifid","species","specieskey","datasetkey"]]
    projection=[norm+" AS label",date+" AS eventdate",lic+" AS license"]+[C(k)+" AS "+k for k in ["gbifid","specieskey","datasetkey","decimallongitude","decimallatitude","samplingprotocol","occurrenceremarks","behavior","establishmentmeans"]]
    frames=[];n=0
    for i,u in enumerate(urls):
        q="SELECT "+",".join(projection)+" FROM "+source(u)+" WHERE "+" AND ".join(filters)
        d=con.execute(q).df();n+=len(d);ck(n<=3000000,"record cap")
        frames.append(d);R["snapshot"]["partitions"].append({"partition":i,"rows":len(d)});save()
    con.close();d=pd.concat(frames,ignore_index=True);del frames
    ck(d.gbifid.notna().all() and d.gbifid.nunique()==len(d),"unique GBIF IDs")
    def normtext(k):return d[k].fillna("").astype(str).str.strip().str.lower()
    txt=normtext("samplingprotocol")+" "+normtext("occurrenceremarks")+" "+normtext("behavior")
    captive=txt.str.contains(r"\b(captive|captivity|zoo specimen|in captivity|rehabilitation|animal rescue)\b",regex=True)|normtext("establishmentmeans").str.contains(r"captive|cultivated|managed",regex=True)
    roost=txt.str.contains(r"\b(roost|roosting|roost count|hibernaculum|hibernation|winter census|maternity colony|emergence count|cave count|bat box check|bat box inspection)\b",regex=True)
    keys=d.groupby("label").specieskey.nunique();names=d.groupby("specieskey").label.nunique()
    ok=d.label.isin(keys[keys==1].index)&d.specieskey.isin(names[names==1].index)&d.datasetkey.astype(str).str.strip().ne("")&~(captive|roost)
    R["record_attrition"]={"raw_selected":len(d),"captive":int(captive.sum()),"roost":int(roost.sum()),"name_key_ambiguous":int((~d.label.isin(keys[keys==1].index)|~d.specieskey.isin(names[names==1].index)).sum()),"screened":int(ok.sum())}
    d=d.loc[ok,["label","datasetkey","eventdate","decimallongitude","decimallatitude"]].copy()
    p=Transformer.from_crs(4326,6933,always_xy=True);x,y=p.transform(d.decimallongitude.to_numpy(),d.decimallatitude.to_numpy());ck(np.isfinite(x).all() and np.isfinite(y).all(),"finite projected coordinates")
    a=A["transform"];r=np.floor((y-a[5])/a[4]).astype(int);c=np.floor((x-a[2])/a[0]).astype(int)
    lookup=np.full(tuple(A["shape"]),-1,np.int32);lookup[A["row"],A["col"]]=np.arange(len(A["row"]))
    inside=(r>=0)&(r<A["shape"][0])&(c>=0)&(c<A["shape"][1]);ii=np.full(len(r),-1,int);ii[inside]=lookup[r[inside],c[inside]]
    valid=ii>=0;d=d.loc[valid,["label","datasetkey","eventdate"]].copy();ii=ii[valid]
    d["region"]=A["regions"][A["region"][ii]];d["row"]=A["row"][ii];d["col"]=A["col"][ii]
    d["source"]=d.datasetkey.astype(str).map(lambda s:sha(s.encode())[:24]);d["year"]=pd.to_datetime(d.eventdate).dt.year.astype(int)
    d["taxon"]=d.label.map({s:i for i,s in enumerate(M["names"])}).astype(int)
    d["contemporary"]=pd.to_datetime(d.eventdate).between(pd.Timestamp("2019-04-17"),pd.Timestamp("2023-03-16"))
    R["record_attrition"]["in_forest_records"]=len(d);R["record_attrition"]["in_forest_taxa"]=d.taxon.nunique()
    R["records_by_region"]={r:{"records":len(g),"taxa":g.taxon.nunique(),"datasets":g.source.nunique(),"cells":len(g[["row","col"]].drop_duplicates()),"contemporary_records":int(g.contemporary.sum())} for r,g in d.groupby("region")}
    return d[["region","row","col","source","year","taxon","contemporary"]]
def counts(m):
    a=(m==1).astype(np.float32);k=(m!=0).astype(np.float32)
    return np.stack([k@k.T,a@k.T,a@a.T]).astype(np.int64)
def donor_factory(M,A):
    r=A["row"].astype(int);c=A["col"].astype(int);reg=A["regions"][A["region"]];idx={x:np.flatnonzero(reg==x) for x in A["regions"]}
    total={(g,s):counts(M[g][:,ix]) for g in ["guard24","guard12"] for s,ix in idx.items()}
    cache={};audit=[]
    def donor(region,br,bc,grain,guard):
        key=(region,br,bc,grain,guard)
        if key not in cache:
            ix=idx[region];omit=(r[ix]>=br*grain-1)&(r[ix]<(br+1)*grain+1)&(c[ix]>=bc*grain-1)&(c[ix]<(bc+1)*grain+1)
            q=total[(guard,region)]-counts(M[guard][:,ix[omit]]);n=len(ix)-int(omit.sum())
            kn,pa,both=q;un=pa+pa.T-both
            ck((both>=0).all() and (both<=pa).all() and (both<=pa.T).all() and (un<=kn).all() and (kn<=n).all(),"donor counts")
            eligible=(np.diag(kn)>=100)&(np.diag(pa)>=20)
            valid=(kn>=100)&(un>=20)
            K=np.divide(both,un,out=np.zeros_like(both,float),where=valid);np.fill_diagonal(K,0.);np.fill_diagonal(valid,True)
            ck(np.allclose(K,K.T,atol=0,rtol=0) and (K>=0).all() and (K<=1).all(),"affinity symmetry")
            # Independent literal donor counts, every new cache, three fixed dyads.
            m=M[guard][:,ix[~omit]]
            for i,j in [(0,1),(17,77),(45,159)]:
                a=m[i];b=m[j];ok=(a!=0)&(b!=0);ck([int(kn[i,j]),int(pa[i,j]),int(pa[j,i]),int(both[i,j])]==[int(ok.sum()),int(((a==1)&ok).sum()),int(((b==1)&ok).sum()),int(((a==1)&(b==1)).sum())],"literal donor count")
            audit.append((region,grain,n,int(eligible.sum())))
            cache[key]=(K,eligible,valid)
        return cache[key]
    return donor,cache,audit
def pair_candidates(d,donor):
    d=d.drop_duplicates(["region","source","year","row","col","taxon"]).copy()
    d["b40r"]=d.row//40;d["b40c"]=d.col//40
    rows=[];census={}
    for (region,src,year,br,bc),g in d.groupby(["region","source","year","b40r","b40c"],sort=True):
        dic={tuple(k):set(v.taxon) for k,v in g.groupby(["row","col"],sort=True)}
        if len(dic)<2:continue
        b80r,b80c=br//2,bc//2;info=census.setdefault(region,{"candidate_pairs":0,"raw_both_multitaxon":0,"raw_swappable":0,"common_taxon_support":0,"common_pair_affinity_support":0})
        mats=[donor(region,br if grain==40 else b80r,bc if grain==40 else b80c,grain,guard) for guard,grain in SETTINGS]
        eligible=np.logical_and.reduce([x[1] for x in mats]);valid=np.logical_and.reduce([x[2] for x in mats])
        for (r,c),a0 in dic.items():
            for dr,dc in OFFSETS:
                b0=dic.get((r+dr,c+dc))
                if b0 is None:continue
                info["candidate_pairs"]+=1
                if len(a0)<2 or len(b0)<2:continue
                info["raw_both_multitaxon"]+=1
                if not a0-b0 or not b0-a0:continue
                info["raw_swappable"]+=1
                a=np.array(sorted(x for x in a0 if eligible[x]),int);b=np.array(sorted(x for x in b0 if eligible[x]),int)
                if len(a)<2 or len(b)<2:continue
                u=np.setdiff1d(a,b);v=np.setdiff1d(b,a)
                if not len(u) or not len(v):continue
                info["common_taxon_support"]+=1
                union=np.union1d(a,b)
                if not valid[np.ix_(union,union)].all():continue
                info["common_pair_affinity_support"]+=1
                rows.append((region,src,int(year),int(br),int(bc),a,b,u,v,mats))
    return rows,census,len(d)
def calc(K,a,b,u,v,restrict=None):
    ma=len(a)*(len(a)-1)/2;mb=len(b)*(len(b)-1)/2
    F=.5*(K[np.ix_(a,a)].sum()/2/ma+K[np.ix_(b,b)].sum()/2/mb)
    uv=K[np.ix_(u,v)]
    da=K[np.ix_(u,a)].sum(1)[:,None]-K[np.ix_(v,a)].sum(1)[None,:]+uv
    db=K[np.ix_(v,b)].sum(1)[None,:]-K[np.ix_(u,b)].sum(1)[:,None]+uv
    delta=.5*(da/ma+db/mb)
    if restrict is not None:delta=delta[restrict]
    return float(F),float(F-delta.mean()),float(delta.mean())
def literal(K,a,b,u,v,mask=None):
    def f(a,b):
        return .5*(np.mean([K[i,j] for i,j in itertools.combinations(a,2)])+np.mean([K[i,j] for i,j in itertools.combinations(b,2)]))
    obs=f(a,b);vals=[]
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            if mask is not None and not mask[i,j]:continue
            aa=[y if k==x else k for k in a];bb=[x if k==y else k for k in b];vals.append(f(aa,bb))
    return obs,float(np.mean(vals)),float(obs-np.mean(vals))
def support(rows,fam):
    out={}
    for mode in ["all","same_family"]:
        by={}
        for region in R["maps"]["regions"]:
            q=[];taxa=set()
            for r,src,y,br,bc,a,b,u,v,_ in rows:
                if r!=region:continue
                if mode=="same_family":
                    same=fam[u,None]==fam[v][None,:]
                    if not same.any():continue
                    taxa.update(u[same.any(1)].tolist());taxa.update(v[same.any(0)].tolist())
                else:taxa.update(u.tolist());taxa.update(v.tolist())
                q.append((src,y,br,bc))
            n=len(q);b40=len(set((br,bc) for _,_,br,bc in q));b80=len(set((br//2,bc//2) for _,_,br,bc in q));sources=len(set(s for s,_,_,_ in q))
            gate=(n>=100 and b40>=10 and b80>=5 and sources>=5 and len(taxa)>=10) if mode=="all" else (n>=50 and b40>=5 and b80>=3 and sources>=3 and len(taxa)>=5)
            by[region]={"pairs":n,"blocks480":b40,"blocks960":b80,"datasets":sources,"swappable_taxa":len(taxa),"pass":bool(gate)}
        regs=[k for k,v in by.items() if v["pass"]]
        out[mode]={"regions":by,"admitted_regions":regs,"broad":bool(len(regs)>=4 and len(set(regs)&MAINREG)>=2)}
    return out
def evaluate(rows,sup,fam,era):
    out=[];checks=0;maxerr=0.
    for r,s,y,br,bc,a,b,u,v,mats in rows:
        same=fam[u,None]==fam[v][None,:]
        for mode,mask in [("all",None),("same_family",same)]:
            if r not in sup[mode]["admitted_regions"] or (mask is not None and not mask.any()):continue
            for (guard,grain),(K,_,_) in zip(SETTINGS,mats):
                obs,ref,delta=calc(K,a,b,u,v,mask)
                ck(abs(obs-ref-delta)<1e-12 and 0<=obs<=1+1e-12 and 0<=ref<=1+1e-12,"swap score identity")
                if checks<2000:
                    z=literal(K,a,b,u,v,mask);err=max(abs(x-q) for x,q in zip((obs,ref,delta),z));ck(err<1e-12,"literal swap replay")
                    rev=calc(K,b,a,v,u,None if mask is None else mask.T);err=max(err,max(abs(x-q) for x,q in zip((obs,ref,delta),rev)));ck(err<1e-12,"swap reversal");maxerr=max(maxerr,err);checks+=1
                out.append((era,mode,r,s,y,br,bc,guard,grain,obs,ref,delta))
    R.setdefault("audit",{})[era]={"literal_pair_setting_checks":checks,"max_abs_error":maxerr}
    return pd.DataFrame(out,columns=["era","mode","region","source","year","br","bc","guard","grain","observed","swapped","delta"])
def block_summary(d,grain):
    a=d.groupby(["region","source","year","br","bc"],as_index=False).agg(observed=("observed","mean"),swapped=("swapped","mean"),delta=("delta","mean"),pairs=("delta","size"))
    if grain==80:
        a["br"]//=2;a["bc"]//=2
        a=a.groupby(["region","source","year","br","bc"],as_index=False).agg(observed=("observed","mean"),swapped=("swapped","mean"),delta=("delta","mean"),pairs=("pairs","sum"))
    a["weight"]=1.
    parents=[]
    for key in ["region","source","year"]:
        a["weight"]/=a.groupby(parents)[key].transform("nunique") if parents else a[key].nunique()
        parents.append(key)
    a["weight"]/=a.groupby(parents).delta.transform("size")
    ck(abs(a.weight.sum()-1)<1e-10,"block hierarchy")
    return a
def summarize(d,grain):
    a=block_summary(d,grain);reg={}
    for r,g in a.groupby("region"):
        w=g.weight.to_numpy();reg[r]={k:float(w@g[k].to_numpy()/w.sum()) for k in ["observed","swapped","delta"]}
    vals={k:float(a.weight@a[k]) for k in ["observed","swapped","delta"]}
    ck(abs(vals["observed"]-vals["swapped"]-vals["delta"])<1e-12,"aggregate identity")
    rng=np.random.default_rng(20261203);bs=np.zeros(1999)
    for _,g in a.groupby(["region","source","year"],sort=True):
        n=len(g);draw=rng.multinomial(n,np.full(n,1/n),size=1999)
        bs+=(draw@g.delta.to_numpy()/n)*g.weight.sum()
    omit={r:float(np.mean([x["delta"] for k,x in reg.items() if k!=r])) for r in reg} if len(reg)>1 else {}
    top=d.source.value_counts().index[0];b=d[d.source!=top];largest=None
    if len(b) and b.region.nunique()==d.region.nunique():
        q=block_summary(b,grain);largest=float(q.weight@q.delta)
    receipt={"pairs":len(d),"regions":reg,"means":vals,"interval":np.quantile(bs,[.025,.975]).tolist(),"omit_region":omit,"largest_dataset_pair_share":float((d.source==top).mean()),"omit_largest_dataset_delta":largest,"dataset_scores":{r:{k:float(g.weight@g.delta/g.weight.sum()) for k,g in u.groupby("source")} for r,u in a.groupby("region")}}
    a["block"]=a.apply(lambda q:sha(f"{q.region}:{q.br}:{q.bc}:{grain}".encode())[:20],axis=1);a=a.drop(columns=["br","bc"])
    return receipt,a
def screen(sup,res,mode):
    if not sup[mode]["broad"]:return False
    primary=res[mode+"_guard24_40"];vals=primary["regions"];n=len(vals)
    return bool(primary["means"]["delta"]>0 and primary["interval"][0]>0 and sum(q["delta"]>0 for q in vals.values())>=int(np.ceil(.75*n)) and min(primary["omit_region"].values())>0 and all(res[f"{mode}_{g}_{k}"]["means"]["delta"]>0 for g,k in SETTINGS))
def toy():
    rng=np.random.default_rng(29);x=rng.random((7,7));K=(x+x.T)/2;np.fill_diagonal(K,0.)
    a=np.array([0,1,2,3]);b=np.array([2,3,4,5,6]);u=np.setdiff1d(a,b);v=np.setdiff1d(b,a)
    ck(np.max(abs(np.array(calc(K,a,b,u,v))-np.array(literal(K,a,b,u,v))))<1e-12,"toy swap")
def main():
    toy();M,A,fam=load();R["status"]="EXTRACT";save();d=extract(M,A);R["status"]="SUPPORT";save()
    donor,cache,audit=donor_factory(M,A);tables=[];R["eras"]={}
    for era,obs in [("historical_2000_2023",d),("contemporary",d[d.contemporary])]:
        rows,census,n=pair_candidates(obs,donor);sup=support(rows,fam)
        q={"recorded_label_rows":n,"pair_attrition":census,"common_pairs":len(rows),"support":sup,"results":{}}
        R["eras"][era]=q;save()
        s=evaluate(rows,sup,fam,era)
        if len(s):
            for (mode,g,grain),x in s.groupby(["mode","guard","grain"],sort=True):
                name=f"{mode}_{g}_{grain}";q["results"][name],a=summarize(x,int(grain));a.insert(0,"setting",name);a.insert(0,"era",era);tables.append(a)
        q["screens"]={mode:screen(sup,q["results"],mode) for mode in ["all","same_family"]};save()
        del rows,s
    if tables:pd.concat(tables,ignore_index=True).to_csv(OUT/"aggregate_block_scores.csv",index=False)
    R["donor_cache"]={"matrices":len(cache),"literal_count_checks":len(audit)*3}
    a=R["eras"]["historical_2000_2023"];b=R["eras"]["contemporary"]
    R["historical_screen"]=a["screens"]["all"]
    R["contemporary_sign_supported"]=bool(b["support"]["all"]["broad"] and all(b["results"][f"all_{g}_{k}"]["means"]["delta"]>0 for g,k in SETTINGS))
    R["temporally_supported"]=bool(R["historical_screen"] and R["contemporary_sign_supported"])
    R["status"]="COMPLETE" if a["support"]["all"]["broad"] else "BROAD_SUPPORT_STOP";save()
if __name__=="__main__":
    try:main()
    except Exception as e:R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:160] if isinstance(e,ValueError) else None);save();raise
