"""V2A — fixed snapshot and environmental support for the V1 mapped taxa."""
import hashlib,io,json,re,sys,zipfile
from pathlib import Path
from collections import Counter
from urllib.parse import quote
import duckdb,numpy as np,pandas as pd,requests
from affine import Affine
from pyproj import Transformer
sys.path.insert(0,str(Path("prospective/macro_community_fd").resolve()))
import macro_fd_v5_structure as v5
from macro_fd_v16_batamp_structure import CLIM_HASH,ENV_HASH
OUT=Path("layered_v2a");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"695eeec129ea297a0edbce732cbf42f944e0a04c","doi":"10.15468/dl.8yrbe7","scope":"horizontal observation support only; no occupancy or model fit"}
def sha(x):return hashlib.sha256(x).hexdigest()
def ck(x,m):
    if not x:raise ValueError(m)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V2A_STAGE",R["status"],flush=True)
def archive(path,pin):
    raw=Path(path).read_bytes();ck(sha(raw)==pin,"archive "+path);z=zipfile.ZipFile(io.BytesIO(raw));ck(z.testzip() is None,"CRC "+path);return z
def member(z,name,pin):
    a=[n for n in z.namelist() if Path(n).name==name];ck(len(a)==1,"unique member "+name)
    raw=z.read(a[0]);ck(sha(raw)==pin,"member "+name);return raw
def v1():
    z=archive("v1.zip","56c09a170cea9e766fdd52e320a0dac8586fe928af2bab0480031d8809797e75")
    manifest=json.loads(member(z,"profiles_manifest.json","38b42984726dd0fd41b73514fa7b561d00938076a09a7215e702f3702af1fc9f"))
    support={};mask=None;aff=None
    for study,pin in [("bernard","b615c34c758a86636e97be9bce3b5fc3ad6e2a7eeace1fca12040da0cf575ed0"),("gregorin","3e92385624febe741dedf5498e17c8a4ed32d8c6efd3c185d51177658a8c8416")]:
        with np.load(io.BytesIO(member(z,study+"_potential_layer_mass.npz",pin)),allow_pickle=False) as a:
            m=a["valid_mask"];t=a["affine"];sp=a["species"].tolist();H=a["horizontal"];J=a["joint"]
            ck(m.shape==(142,360) and m.sum()==969 and str(a["crs"])=="EPSG:6933","V1 frame")
            ck(len(sp)==len(H)==len(J) and np.max(abs(J.sum(1)-H))<1e-12 and np.max(abs(H.sum((1,2))-1))<1e-12 and np.max(abs(J.sum((1,2,3))-1))<1e-12,"V1 mass")
            ck((H[:,~m]==0).all() and (H>=0).all() and (J>=0).all(),"V1 positive support")
            if mask is None:mask=m.copy();aff=t.copy()
            else:ck(np.array_equal(mask,m) and np.array_equal(aff,t),"scenario grid identity")
            for s,hh in zip(sp,H):
                ss=hh.ravel()>0
                if s in support:ck(np.array_equal(support[s],ss),"shared horizontal support")
                else:support[s]=ss
                rec=[r for r in manifest if r["species"]==s and r["study"].lower()==study]
                ck(len(rec)==1 and rec[0]["positive_cells"]==int(ss.sum()),"manifest replay")
    ck(len(support)==29 and len(manifest)==34,"V1 roster")
    R["v1"]={"taxa":sorted(support),"scenario_profiles":len(manifest),"cells":int(mask.sum()),"affine":aff.tolist()}
    return support,mask,Affine(*aff)
def literal(x):return "'"+str(x).replace("'","''")+"'"
def inventory():
    z=archive("snapshot.zip","9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5")
    raw=member(z,"object_inventory.json","14692b344c86a9f392f987924921d2c4cc723483a1669d808192d5003b0a3fae")
    obs=json.loads(raw);ck(len(obs)==8 and sum(x["size"] for x in obs)==9077637625,"source inventory")
    urls=[]
    for o in obs:
        u="https://gbif-public-data.s3.us-east-1.amazonaws.com/"+quote(o["key"],safe="/=")
        h=requests.head(u,timeout=(15,45));h.raise_for_status()
        ck(int(h.headers["Content-Length"])==o["size"] and h.headers["ETag"].strip('"')==o["etag"].strip('"'),"source object identity")
        urls.append(u)
    R["snapshot"]={"inventory_sha256":sha(raw),"verified_objects":len(urls),"bytes":sum(x["size"] for x in obs)}
    return urls
def extract(urls,mask,T,support):
    con=duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
    source="read_parquet(["+",".join(map(literal,urls))+"], hive_partitioning=false)"
    cols={r[0].lower():r[0] for r in con.execute("DESCRIBE SELECT * FROM "+source).fetchall()}
    fields=["gbifid","datasetkey","species","specieskey","order","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","eventdate","basisofrecord","occurrencestatus","hasgeospatialissues","license","establishmentmeans","behavior","samplingprotocol","occurrenceremarks","habitat"]
    ck(set(fields)<=set(cols),"snapshot schema")
    C=lambda k:'"'+cols[k]+'"'
    b="upper(replace(CAST("+C("basisofrecord")+" AS VARCHAR),' ','_'))"
    license="upper(replace(CAST("+C("license")+" AS VARCHAR),' ','_'))"
    flag="regexp_matches(lower(concat_ws(' ', "+",".join("CAST("+C(k)+" AS VARCHAR)" for k in fields[-5:])+")), '(^|[^a-z])(captive|captivity|roost|roosting|cautivo|cautiva|cativeiro|cativo)([^a-z]|$)')"
    filters=[C("order")+"='Chiroptera'",C("decimallongitude")+" BETWEEN -110 AND -34",C("decimallatitude")+" BETWEEN -35 AND 25",C("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 500","TRY_CAST("+C("eventdate")+" AS DATE) BETWEEN DATE '2019-04-17' AND DATE '2023-03-16'","upper(replace(CAST("+C("occurrencestatus")+" AS VARCHAR),' ','')) IN ('PRESENT','DETECTED')","TRY_CAST("+C("hasgeospatialissues")+" AS BOOLEAN)=false"]+[C(k)+" IS NOT NULL" for k in ["gbifid","species","specieskey","datasetkey"]]
    query="SELECT "+",".join(C(k)+" AS "+k for k in ["gbifid","datasetkey","species","specieskey","decimallatitude","decimallongitude"])+",year(TRY_CAST("+C("eventdate")+" AS DATE)) AS eventyear,"+b+" AS basis,"+license+" AS license,"+flag+" AS flagged FROM "+source+" WHERE "+" AND ".join(filters)
    # Raw records only exist in runner temporary workspace; never upload.
    con.execute("COPY ("+query+") TO 'v2a_temp.parquet' (FORMAT PARQUET, COMPRESSION ZSTD)")
    tab="read_parquet('v2a_temp.parquet')"
    n,nu=con.execute("SELECT count(*),count(DISTINCT gbifid) FROM "+tab).fetchone();ck(n==nu and n<=3000000,"unique IDs / row cap")
    stats=con.execute("SELECT basis,license,flagged,count(*) FROM "+tab+" GROUP BY ALL ORDER BY ALL").fetchall()
    R["raw_support"]={"records":n,"basis_license_flag_counts":[list(s) for s in stats]}
    d=con.execute("SELECT species,CAST(specieskey AS VARCHAR) AS specieskey,CAST(datasetkey AS VARCHAR) AS datasetkey,eventyear,license,decimallongitude,decimallatitude FROM "+tab+" WHERE basis IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION') AND license IN ('CC0_1_0','CC_BY_4_0','CC_BY_NC_4_0') AND NOT flagged").df()
    Path("v2a_temp.parquet").unlink();con.close()
    d["species"]=d.species.str.strip().str.casefold().str.replace(r"\s+","_",regex=True)
    d=d[d.species.str.fullmatch(r"[a-z]+_[a-z-]+")].copy()
    ck(not d[["specieskey","datasetkey","eventyear"]].isna().any().any(),"retained lineage")
    x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(d.decimallongitude.to_numpy(),d.decimallatitude.to_numpy())
    ck(np.isfinite(x).all() and np.isfinite(y).all(),"projected coordinates")
    col,row=(~T)*(x,y);row=np.floor(row).astype(int);col=np.floor(col).astype(int)
    inside=(row>=0)&(row<mask.shape[0])&(col>=0)&(col<mask.shape[1]);ck(inside.all(),"box raster support")
    d["cell"]=np.ravel_multi_index((row,col),mask.shape);d["in_domain"]=mask.ravel()[d.cell]
    R["observation_support"]={"exact_binomial_records":len(d),"domain_records":int(d.in_domain.sum()),"outside_domain_records":int((~d.in_domain).sum()),"all_bat_taxa":int(d.species.nunique()),"domain_taxa":int(d.loc[d.in_domain,"species"].nunique())}
    focal=[]
    for name,foot in sorted(support.items()):
        g=d[d.species==name];keys=sorted(g.specieskey.unique());gin=g[g.in_domain]
        focal.append({"species":name,"snapshot_keys":keys,"exact_key_unambiguous":bool(len(keys)==1 and d.loc[d.specieskey==keys[0],"species"].nunique()==1) if len(keys)==1 else False,"box_records":len(g),"domain_records":len(gin),"in_range_domain_records":int(foot[gin.cell].sum()),"outside_range_domain_records":int((~foot[gin.cell]).sum())})
    R["focal_source"]=focal
    d=d[d.in_domain].groupby(["species","specieskey","cell","datasetkey","eventyear","license"],as_index=False).size().rename(columns={"size":"records"})
    ck(int(d.records.sum())==R["observation_support"]["domain_records"],"aggregate count conservation")
    d.to_csv(OUT/"domain_source_year_species_cells.csv",index=False)
    return d
def predictors(mask,T):
    src={};v5.OUT=OUT/"environment_intermediate.json";tx,ty=v5.edges(T,mask.shape);v5.check_overlap()
    climate,cc=v5.climate(src,tx,ty);ck(src["climate"]["sha256"]==CLIM_HASH and src["climate"]["common_valid_pixels"]==808053,"climate replay")
    veg,vc=v5.gedi(src,tx,ty);ck({k:x["sha256"] for k,x in src["GEDI"]["metrics"].items()}==ENV_HASH and src["GEDI"]["common_native_pixels"]==749456,"GEDI replay")
    inv=Transformer.from_crs(6933,4326,always_xy=True)
    xx=T.c+(np.arange(mask.shape[1])+.5)*T.a;yy=T.f+(np.arange(mask.shape[0])+.5)*T.e
    lon=np.asarray(inv.transform(xx,np.zeros_like(xx))[0]);lat=np.asarray(inv.transform(np.zeros_like(yy),yy)[1])
    ye=T.f+np.arange(mask.shape[0]+1)*T.e;edge=np.asarray(inv.transform(np.zeros_like(ye),ye)[1])
    latok=(np.maximum(edge[:-1],edge[1:])<=51.6)&(np.minimum(edge[:-1],edge[1:])>=-51.6)
    box=(latok&(lat>=-35)&(lat<=25))[:,None]&((lon>=-110)&(lon<=-34))[None,:]
    forest=(vc>=.5)&np.isfinite(veg).all(1)&(veg[:,0]>5)&(veg[:,1]>=.3)&(veg[:,2]>0)
    ck(np.array_equal(box.ravel()&forest,mask.ravel()),"exact V1 forest mask replay")
    ids=np.flatnonzero(mask.ravel());row,col=np.unravel_index(ids,mask.shape)
    features=np.c_[climate[ids],np.log1p(veg[ids,0]),veg[ids,1],np.log1p(veg[ids,2]),veg[ids,3],cc[ids],vc[ids]]
    names=[f"bio{i}" for i in v5.BIO]+["log1p_RH98","cover","log1p_PAI","lower_PAVD_fraction","climate_area","GEDI_area"]
    d=pd.DataFrame(features,columns=names);d.insert(0,"cell",ids);d["row"]=row;d["col"]=col;d["block"]=[f"{i//5}:{j//5}" for i,j in zip(row,col)]
    d["valid_model"]=(cc[ids]>=.5)&np.isfinite(features).all(1)
    R["environment"]={"cells":len(d),"valid_model_cells":int(d.valid_model.sum()),"climate":src["climate"],"GEDI":src["GEDI"]}
    d.to_csv(OUT/"domain_predictors.csv",index=False)
    return d
def foldmap(vals):
    return {k:i%5 for i,k in enumerate(sorted(set(vals),key=lambda s:(sha(str(s).encode()),str(s))))}
def census(obs,cells,support):
    c=cells[cells.valid_model].copy()
    d=obs.merge(c[["cell","block"]],on="cell",validate="many_to_one")
    keys=["datasetkey","eventyear","block","cell"]
    d=d.drop_duplicates(keys+["species"]).copy()
    bf=foldmap(c.block);sf=foldmap(d.datasetkey)
    pd.DataFrame([dict(kind="block",key=k,fold=f) for k,f in bf.items()]+[dict(kind="dataset",key=k,fold=f) for k,f in sf.items()]).to_csv(OUT/"folds.csv",index=False)
    strata=keys[:-1];unamb={r["species"]:r["exact_key_unambiguous"] for r in R["focal_source"]}
    allcells=d[keys].drop_duplicates()
    reports=[];rows=[]
    for name in sorted(support):
        pos=d.loc[d.species==name,keys].drop_duplicates()
        other=allcells.merge(pos,on=keys,how="left",indicator=True);neg=other[other._merge=="left_only"][keys]
        common=pos[strata].drop_duplicates().merge(neg[strata].drop_duplicates(),on=strata,validate="one_to_one")
        P=pos.merge(common,on=strata,validate="many_to_one");N=neg.merge(common,on=strata,validate="many_to_one")
        for g in [P,N]:
            g["block_fold"]=g.block.map(bf);g["source_fold"]=g.datasetkey.map(sf)
        blocks=P.groupby("block").cell.nunique()
        global_gate=bool(unamb[name] and P.cell.nunique()>=30 and (blocks>=3).sum()>=4 and P.datasetkey.nunique()>=3 and N.cell.nunique()>=20 and len(common)>=10)
        folds=[];covered=0
        for b in range(5):
            for s in range(5):
                te=P[(P.block_fold==b)&(P.source_fold==s)]
                if not len(te):continue
                tr=P[(P.block_fold!=b)&(P.source_fold!=s)];nr=N[(N.block_fold!=b)&(N.source_fold!=s)]
                gate=bool(tr.cell.nunique()>=20 and tr.block.nunique()>=3 and tr.datasetkey.nunique()>=2 and nr.cell.nunique()>=10)
                if gate:covered+=len(te)
                folds.append({"block_fold":b,"source_fold":s,"test_positive_labels":len(te),"train_positive_cells":tr.cell.nunique(),"train_blocks":tr.block.nunique(),"train_datasets":tr.datasetkey.nunique(),"train_other_label_cells":nr.cell.nunique(),"support":gate})
        cov=covered/len(P) if len(P) else 0.
        admit=bool(global_gate and cov>=.8)
        reports.append(dict(species=name,exact_key_unambiguous=unamb[name],observed_positive_cells=pos.cell.nunique(),comparable_positive_cells=P.cell.nunique(),comparable_positive_labels=len(P),comparable_negative_label_cells=N.cell.nunique(),blocks_ge3=int((blocks>=3).sum()),datasets=P.datasetkey.nunique(),strata=len(common),global_gate=global_gate,holdout_positive_coverage=cov,admitted=admit,folds=folds))
        if admit:
            for g,y in [(P,1),(N,0)]:
                rr=g.copy();rr["focal_species"]=name;rr["label"]=y;rows.append(rr)
    R["model_support"]=reports;R["admitted_species"]=[r["species"] for r in reports if r["admitted"]]
    if rows:pd.concat(rows,ignore_index=True).to_csv(OUT/"admitted_conditional_labels.csv",index=False)
    pd.DataFrame([{k:v for k,v in x.items() if k!="folds"} for x in reports]).to_csv(OUT/"species_support.csv",index=False)
def main():
    support,mask,T=v1();save()
    R["status"]="SNAPSHOT";save();urls=inventory();obs=extract(urls,mask,T,support);save()
    R["status"]="ENVIRONMENT";save();cells=predictors(mask,T);save()
    R["status"]="SUPPORT";save();census(obs,cells,support)
    R["status"]="COMPLETE_SUPPORT_ONLY";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        # No raw record strings, secrets or raw locations in errors.
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,ValueError) else None);save();raise
