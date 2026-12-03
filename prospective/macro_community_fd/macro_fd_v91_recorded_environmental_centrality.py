"""V91: conditional environmental centrality of observed bat labels in mapped ranges."""
import io,json,zipfile,hashlib,math
from pathlib import Path
from urllib.parse import quote
import duckdb,numpy as np,pandas as pd,requests
from pyproj import Transformer
import macro_fd_v89_recorded_affinity as v
OUT=Path("v91_environmental_centrality");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"9198678e829de1c34f1d861ad464d0b919b75cfa","scope":"within mapped ranges, conditional recorded-cell opportunity; not occupancy, selection or altitude"}
ck=v.ck;sha=v.sha
SET=[(g,k) for g in ["guard24","guard12"] for k in [40,80]]
DOM={"C":slice(2,8),"S":slice(0,2),"Q":slice(8,10),"G":slice(10,12)}
MET=[a+b for a in ["E_","R_","A_"] for b in DOM]+["C_S","S_C","A_C_A_S"]
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V91_STAGE",R["status"],flush=True)
def read_pin(path,pin,member,mhash):
    b=Path(path).read_bytes();ck(sha(b)==pin,"archive "+path)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        ck(z.testzip() is None,"CRC "+path);b=z.read(member);ck(sha(b)==mhash,"member "+member);return b
def load():
    prior=json.loads(read_pin("v90.zip","e2bff6066956410a7f6527060c66a644a6104f108184ba0acd76caa0e4304863","receipt.json","2b4e99d825ac0dbd0d5b59bef9b87e91ee3d31765a6752ea1635e22a287c67f7"))
    ck(prior["status"]=="BROAD_SUPPORT_STOP","V90 decision")
    v.OUT=OUT/"source_replay";v.OUT.mkdir(exist_ok=True);M,A,fam=v.load()
    E=v.npdata(read_pin("environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf"))
    ck(all(np.array_equal(E[k],A[k]) for k in ["row","col","region","regions"]),"environment grid alignment")
    ck(E["values"].shape==(167361,11) and np.isfinite(E["values"]).all(),"native environmental cache")
    X=np.column_stack([E["values"][:,:10],A["row"],A["col"]]).astype(float)
    R["maps"]=v.R["maps"]
    return prior,M,A,X
def extract(prior,M,A):
    # V89 filters replayed exactly for focal taxa; remove only the focal-name SQL filter to acquire target-group cells.
    z,b=v.archive("snapshot");objects=json.loads(b);z.close()
    ck(len(objects)==8 and sum(a["size"] for a in objects)==9077637625,"snapshot inventory")
    urls=[]
    for a in objects:
        u="https://gbif-public-data.s3.us-east-1.amazonaws.com/"+quote(a["key"],safe="/=")
        h=requests.head(u,timeout=(15,45));h.raise_for_status()
        ck(int(h.headers["Content-Length"])==a["size"] and h.headers["ETag"].strip('"')==a["etag"].strip('"'),"snapshot object identity");urls.append(u)
    R["snapshot"]={"doi":"10.15468/dl.8yrbe7","verified_objects":8,"inventory_sha256":v.SOURCES["snapshot"][3],"duckdb":duckdb.__version__,"partitions":[]};save()
    con=duckdb.connect();con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
    source=lambda u:"read_parquet("+v.lit(u)+",hive_partitioning=false)"
    cols={r[0].lower():r[0] for r in con.execute("DESCRIBE SELECT * FROM "+source(urls[0])).fetchall()}
    fields=["gbifid","datasetkey","species","specieskey","order","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","eventdate","basisofrecord","occurrencestatus","hasgeospatialissues","license","samplingprotocol","occurrenceremarks","behavior","establishmentmeans"]
    ck(set(fields)<=set(cols),"snapshot schema")
    C=lambda k:'"'+cols[k]+'"';date="TRY_CAST("+C("eventdate")+" AS DATE)"
    norm="lower(regexp_replace(trim("+C("species")+"), '[[:space:]]+', '_', 'g'))"
    basis="upper(replace(CAST("+C("basisofrecord")+" AS VARCHAR),' ','_'))"
    status="upper(replace(CAST("+C("occurrencestatus")+" AS VARCHAR),' ',''))"
    lic="upper(replace(CAST("+C("license")+" AS VARCHAR),' ','_'))"
    filters=[C("order")+"='Chiroptera'",C("decimallatitude")+" BETWEEN -51.6 AND 51.6",C("decimallongitude")+" BETWEEN -180 AND 180",date+" BETWEEN DATE '2000-01-01' AND DATE '2023-03-16'",C("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 500",basis+" IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION')",status+" IN ('PRESENT','DETECTED')","TRY_CAST("+C("hasgeospatialissues")+" AS BOOLEAN)=false",lic+" IN ('CC0_1_0','CC_BY_4_0','CC_BY_NC_4_0')"]+[C(k)+" IS NOT NULL" for k in ["gbifid","species","specieskey","datasetkey"]]
    projection=[norm+" AS label",date+" AS eventdate",lic+" AS license"]+[C(k)+" AS "+k for k in ["gbifid","specieskey","datasetkey","decimallongitude","decimallatitude","samplingprotocol","occurrenceremarks","behavior","establishmentmeans"]]
    frames=[];n=0
    for i,u in enumerate(urls):
        d=con.execute("SELECT "+",".join(projection)+" FROM "+source(u)+" WHERE "+" AND ".join(filters)).df();n+=len(d)
        ck(n<=3000000,"fixed target-group extraction cap")
        frames.append(d);R["snapshot"]["partitions"].append({"partition":i,"rows":len(d)});save()
    con.close();d=pd.concat(frames,ignore_index=True);del frames
    ck(d.gbifid.notna().all() and d.gbifid.nunique()==len(d),"unique GBIF IDs")
    def normtext(k):return d[k].fillna("").astype(str).str.strip().str.lower()
    txt=normtext("samplingprotocol")+" "+normtext("occurrenceremarks")+" "+normtext("behavior")
    captive=txt.str.contains(r"\b(captive|captivity|zoo specimen|in captivity|rehabilitation|animal rescue)\b",regex=True)|normtext("establishmentmeans").str.contains(r"captive|cultivated|managed",regex=True)
    roost=txt.str.contains(r"\b(roost|roosting|roost count|hibernaculum|hibernation|winter census|maternity colony|emergence count|cave count|bat box check|bat box inspection)\b",regex=True)
    names=M["names"].tolist();focal=d.label.isin(names)
    def unique_keys(q):
        k=q.groupby("label").specieskey.nunique();s=q.groupby("specieskey").label.nunique()
        return set(k[k==1].index),set(s[s==1].index)
    fk,fs=unique_keys(d[focal]);ak,aks=unique_keys(d)
    fambig=~d.label.isin(fk)|~d.specieskey.isin(fs)
    flagfree=~(roost|captive)&d.datasetkey.astype(str).str.strip().ne("")
    focalok=focal&~fambig&flagfree
    otherok=~focal&d.label.str.fullmatch(r"[a-z-]+_[a-z-]+")&d.label.isin(ak)&d.specieskey.isin(aks)&flagfree
    replay={"raw_selected":int(focal.sum()),"captive":int((focal&captive).sum()),"roost":int((focal&roost).sum()),"name_key_ambiguous":int((focal&fambig).sum()),"screened":int(focalok.sum())}
    R["target_group"]={"selected_records":len(d),"focal_screened":int(focalok.sum()),"other_screened":int(otherok.sum())}
    d=d.loc[focalok|otherok,["label","datasetkey","eventdate","decimallongitude","decimallatitude"]].copy();del txt,captive,roost,focalok,otherok
    p=Transformer.from_crs(4326,6933,always_xy=True);x,y=p.transform(d.decimallongitude.to_numpy(),d.decimallatitude.to_numpy());ck(np.isfinite(x).all() and np.isfinite(y).all(),"projected coordinates")
    a=A["transform"];r=np.floor((y-a[5])/a[4]).astype(int);c=np.floor((x-a[2])/a[0]).astype(int)
    lookup=np.full(tuple(A["shape"]),-1,np.int32);lookup[A["row"],A["col"]]=np.arange(len(A["row"]))
    inside=(r>=0)&(r<A["shape"][0])&(c>=0)&(c<A["shape"][1]);ii=np.full(len(r),-1,int);ii[inside]=lookup[r[inside],c[inside]]
    valid=ii>=0;d=d.loc[valid,["label","datasetkey","eventdate"]].copy();ii=ii[valid]
    d["cell"]=ii;d["region"]=A["regions"][A["region"][ii]];d["br"]=A["row"][ii]//40;d["bc"]=A["col"][ii]//40
    d["source"]=d.datasetkey.astype(str).map(lambda s:sha(s.encode())[:24]);d["year"]=pd.to_datetime(d.eventdate).dt.year.astype(int)
    d["taxon"]=d.label.map({s:i for i,s in enumerate(names)}).fillna(-1).astype(int)
    d["contemporary"]=pd.to_datetime(d.eventdate).between(pd.Timestamp("2019-04-17"),pd.Timestamp("2023-03-16"))
    f=d[d.taxon>=0]
    replay.update(in_forest_records=len(f),in_forest_taxa=f.taxon.nunique())
    by={r:{"records":len(g),"taxa":g.taxon.nunique(),"datasets":g.source.nunique(),"cells":g.cell.nunique(),"contemporary_records":int(g.contemporary.sum())} for r,g in f.groupby("region")}
    R["focal_replay"]={"record_attrition":replay,"records_by_region":by};save()
    ck(replay==prior["record_attrition"] and by==prior["records_by_region"],"V90 focal record replay")
    R["target_group"].update(in_forest_records=len(d),in_forest_labels=d.label.nunique(),in_forest_cells=d.cell.nunique(),in_forest_sources=d.source.nunique(),regional={r:{"records":len(g),"labels":g.label.nunique(),"cells":g.cell.nunique(),"datasets":g.source.nunique()} for r,g in d.groupby("region")})
    return d[["region","source","year","br","bc","cell","taxon","contemporary"]]
def donor_factory(M,A,X):
    rr=A["row"].astype(int);cc=A["col"].astype(int);reg=A["regions"][A["region"]]
    region_ix={r:np.flatnonzero(reg==r) for r in A["regions"]};tot={};cache={};audit=[]
    def stat(ix):
        x=X[ix];m=[(M[g][:,ix]==1).astype(float) for g in ["guard24","guard12"]]
        return len(ix),x.sum(0),(x*x).sum(0),[(a.sum(1),a@x) for a in m]
    for r,ix in region_ix.items():tot[r]=stat(ix)
    def donor(r,br,bc,k):
        key=(r,br,bc,k)
        if key not in cache:
            ix=region_ix[r];omit=(rr[ix]>=br*k-1)&(rr[ix]<(br+1)*k+1)&(cc[ix]>=bc*k-1)&(cc[ix]<(bc+1)*k+1)
            n,t,t2,s=tot[r];n0,t0,t20,s0=stat(ix[omit]);n-=n0;t=t-t0;t2=t2-t20
            mu=t/n;var=t2/n-mu*mu;ck(n>=100 and np.all(var>1e-12),"regional donor variance")
            sd=np.sqrt(var);res={}
            for g,((ct,su),(ct0,su0)) in zip(["guard24","guard12"],zip(s,s0)):
                ct=ct-ct0;su=su-su0;center=np.divide(su,ct[:,None],out=np.zeros_like(su),where=ct[:,None]>0)
                # Independent literal slice on fixed taxa plus general region moments.
                if len(audit)<100:
                    x=X[ix[~omit]];ck(np.max(abs(x.mean(0)-mu)/(1+abs(mu)))<1e-10,"donor mean")
                    ck(np.max(abs(x.std(0)-sd)/(1+sd))<1e-8,"donor SD")
                    for j in [0,17,77,159]:
                        z=x[M[g][j,ix[~omit]]==1];ck(len(z)==ct[j],"donor taxon count")
                        if len(z):ck(np.max(abs(z.mean(0)-center[j])/(1+abs(center[j])))<1e-10,"donor taxon center")
                res[g]=(ct,center)
            audit.append({"region":r,"grain":k,"donor_cells":n})
            cache[key]=(mu,sd,res)
        return cache[key]
    return donor,cache,audit
def census(d,prior,era,M,A,donor):
    f=d[d.taxon>=0].drop_duplicates(["region","source","year","cell","taxon"])
    ck(len(f)==prior["eras"][era]["recorded_label_rows"],"V90 label roster "+era)
    groups=[];attr={r:{"focal_strata":0,"common_mapped_candidates":0,"observed_support":0,"donor_support":0,"focal_labels":0,"admitted_focal_cells":0} for r in A["regions"]}
    for (r,src,y,br,bc),g in d.groupby(["region","source","year","br","bc"],sort=True):
        c=np.sort(g.cell.unique())
        f=g[g.taxon>=0][["taxon","cell"]].drop_duplicates()
        if not len(f):continue
        a=attr[r];a["focal_strata"]+=f.taxon.nunique();a["focal_labels"]+=len(f)
        if len(c)<5:continue
        dm={}
        for tax,z in f.groupby("taxon",sort=True):
            k=int(tax);eligible=(M["guard24"][k,c]==1)&(M["guard12"][k,c]==1);cand=c[eligible]
            if len(cand)<5:continue
            a["common_mapped_candidates"]+=1;obs=np.isin(cand,z.cell)
            if obs.sum()<1 or (~obs).sum()<2:continue
            a["observed_support"]+=1
            if not dm:dm={40:donor(r,int(br),int(bc),40),80:donor(r,int(br)//2,int(bc)//2,80)}
            if not all(dm[grain][2][guard][0][k]>=100 for guard,grain in SET):continue
            a["donor_support"]+=1;a["admitted_focal_cells"]+=int(obs.sum())
            groups.append((r,src,int(y),int(br),int(bc),k,cand,obs,dm))
    sup={}
    for r in A["regions"]:
        q=[z for z in groups if z[0]==r];b40={(z[3],z[4]) for z in q};b80={(z[3]//2,z[4]//2) for z in q}
        t={"strata":len(q),"taxa":len({z[5] for z in q}),"datasets":len({z[1] for z in q}),"blocks480":len(b40),"blocks960":len(b80),"candidate_cell_instances":sum(len(z[6]) for z in q),"focal_cell_instances":sum(int(z[7].sum()) for z in q)}
        t["passed"]=bool(t["strata"]>=30 and t["taxa"]>=10 and t["datasets"]>=5 and t["blocks480"]>=10 and t["blocks960"]>=5);sup[r]=t
    regs=[r for r,t in sup.items() if t["passed"]]
    return groups,{"recorded_focal_labels":len(f),"target_cells":len(d[["source","year","cell"]].drop_duplicates()),"attrition":attr,"regions":sup,"admitted_regions":regs,"broad":bool(len(regs)>=4 and len(set(regs)&v.MAINREG)>=2)}
def rank(x):
    return (pd.Series(x).rank(method="average").to_numpy()-.5)/len(x)
def evaluate(groups,support,X):
    rows=[];checks=0;maxerr=0.
    for r,src,y,br,bc,k,c,obs,dm in groups:
        if r not in support["admitted_regions"]:continue
        for g,grain in SET:
            mu,sd,s=dm[grain];ct,sc=s[g];x=X[c];rec={}
            for name,sl in DOM.items():
                q=((x[:,sl]-sc[k,sl])/sd[sl])**2;z=((x[:,sl]-mu[sl])/sd[sl])**2
                for pref,dist in [("E_",q.mean(1)),("R_",z.mean(1))]:
                    p=rank(dist);ck(abs(p.mean()-.5)<1e-12,"rank centering")
                    rec[pref+name]=float(.5-p[obs].mean())
                    if checks<2000:
                        # Direct pairwise ranks including ties, independent of pandas ranking.
                        pp=np.array([(np.sum(dist<t)+.5*np.sum(dist==t))/len(dist) for t in dist])
                        err=float(np.max(abs(pp-p)));ck(err<1e-12,"literal midrank");maxerr=max(maxerr,err);checks+=1
                rec["A_"+name]=rec["E_"+name]-rec["R_"+name]
            rec["C_S"]=rec["E_C"]-rec["E_S"];rec["S_C"]=-rec["C_S"];rec["A_C_A_S"]=rec["A_C"]-rec["A_S"]
            rows.append({"region":r,"source":src,"year":y,"br":br,"bc":bc,"guard":g,"grain":grain,"n_candidates":len(c),"n_observed":int(obs.sum()),**rec})
    R.setdefault("rank_audit",[]).append({"literal_rank_comparisons":checks,"max_abs_error":maxerr})
    return pd.DataFrame(rows)
def weight_blocks(d,grain):
    a=d.groupby(["region","source","year","br","bc"],as_index=False).agg({**{k:"mean" for k in MET},"n_candidates":"sum","n_observed":"sum"})
    a["strata"]=d.groupby(["region","source","year","br","bc"],sort=True).size().to_numpy()
    if grain==80:
        a["br"]//=2;a["bc"]//=2
        a=a.groupby(["region","source","year","br","bc"],as_index=False).agg({**{k:"mean" for k in MET},"n_candidates":"sum","n_observed":"sum","strata":"sum"})
    a["weight"]=1.;p=[]
    for x in ["region","source","year"]:
        a["weight"]/=a.groupby(p)[x].transform("nunique") if p else a[x].nunique();p.append(x)
    a["weight"]/=a.groupby(p).strata.transform("size");ck(abs(a.weight.sum()-1)<1e-10,"block hierarchy")
    return a
def summarize(d,grain):
    a=weight_blocks(d,grain);w=a.weight.to_numpy();means={k:float(w@a[k]) for k in MET}
    regs={r:{k:float(np.average(g[k],weights=g.weight)) for k in MET} for r,g in a.groupby("region")}
    ck(max(abs(means["E_"+k]-means["R_"+k]-means["A_"+k]) for k in DOM)<1e-12,"centroid increment identity")
    rng=np.random.default_rng(20261203);bs=np.zeros((1999,len(MET)))
    for _,g in a.groupby(["region","source","year"],sort=True):
        n=len(g);draw=rng.multinomial(n,np.full(n,1/n),size=1999);bs+=(draw@g[MET].to_numpy()/n)*g.weight.sum()
    omit={r:{k:float(np.mean([x[k] for s,x in regs.items() if s!=r])) for k in MET} for r in regs} if len(regs)>1 else {}
    top=d.source.value_counts().index[0];b=d[d.source!=top];leave=None
    if len(b) and b.region.nunique()==d.region.nunique():
        z=weight_blocks(b,grain);leave={k:float(z.weight@z[k]) for k in MET}
    out={"strata":len(d),"means":means,"regions":regs,"interval":dict(zip(MET,np.quantile(bs,[.025,.975],axis=0).T.tolist())),"omit_region":omit,"largest_dataset_stratum_share":float((d.source==top).mean()),"omit_largest_dataset":leave}
    a["block"]=a.apply(lambda q:sha(f"{q.region}:{q.br}:{q.bc}:{grain}".encode())[:20],axis=1);a=a.drop(columns=["br","bc"])
    return out,a
def screen(sup,res,domain):
    if not sup["broad"]:return False
    metrics=["E_"+domain,"A_"+domain,"C_S" if domain=="C" else "S_C"];a=res["guard24_40"];n=len(a["regions"])
    return all(a["means"][k]>0 and a["interval"][k][0]>0 and sum(v[k]>0 for v in a["regions"].values())>=math.ceil(.75*n) and min(v[k] for v in a["omit_region"].values())>0 and all(t["means"][k]>0 for t in res.values()) for k in metrics)
def main():
    ck(np.allclose(rank(np.array([0.,0.,1.,2.])),[.25,.25,.625,.875]),"toy rank")
    prior,M,A,X=load();R["status"]="EXTRACT";save();d=extract(prior,M,A);R["status"]="SUPPORT";save()
    donor,cache,audit=donor_factory(M,A,X);tables=[];R["eras"]={}
    for era,raw in [("historical_2000_2023",d),("contemporary",d[d.contemporary])]:
        # Retain every distinct target-group cell, deduplicate focal labels only; -1 pools other taxa solely for candidate cell support.
        obs=raw.drop_duplicates(["region","source","year","cell","taxon"])
        groups,sup=census(obs,prior,era,M,A,donor);q={"support":sup,"results":{}};R["eras"][era]=q;save()
        z=evaluate(groups,sup,X)
        if len(z):
            for (guard,grain),a in z.groupby(["guard","grain"],sort=True):
                name=f"{guard}_{grain}";q["results"][name],tab=summarize(a,int(grain));tab.insert(0,"setting",name);tab.insert(0,"era",era);tables.append(tab)
        q["screens"]={x:screen(sup,q["results"],x) for x in ["C","S"]};save();del groups,z
    if tables:pd.concat(tables,ignore_index=True).to_csv(OUT/"aggregate_block_scores.csv",index=False)
    R["donor_cache"]={"blocks":len(cache),"direct_checks_first_blocks":min(len(cache),100)}
    a=R["eras"]["historical_2000_2023"];b=R["eras"]["contemporary"]
    R["historical_screens"]=a["screens"]
    R["temporal_sign_supported"]={x:bool(a["screens"][x] and b["support"]["broad"] and all(t["means"][k]>0 for t in b["results"].values() for k in ["E_"+x,"A_"+x,"C_S" if x=="C" else "S_C"])) for x in ["C","S"]}
    R["status"]="COMPLETE" if a["support"]["broad"] else "BROAD_SUPPORT_STOP";save()
if __name__=="__main__":
    try:main()
    except Exception as e:R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,ValueError) else None);save();raise
