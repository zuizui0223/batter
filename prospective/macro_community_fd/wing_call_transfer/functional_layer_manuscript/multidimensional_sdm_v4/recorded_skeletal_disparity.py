"""MD4L raw recorded assemblages: original GBIF snapshot, measured profile, literal range pool.
No fitted SDM outcome. Export aggregated panels, not individual records."""
import sys,io,json,hashlib,zipfile,itertools
from pathlib import Path
from urllib.parse import quote
import numpy as np
import pandas as pd
import requests,duckdb
from affine import Affine
from rasterio.io import MemoryFile
from pyproj import Transformer

inp,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
R={"status":"START","protocol":"05c2f725b51bfee76d04d98805f99cbdde55f547","source_doi":"10.15468/dl.8yrbe7","parts":[],"occupancy_gate":False,"vertical_gate":False}
def need(c,s):
    if not c:raise ValueError(s)
def sha(b):return hashlib.sha256(b).hexdigest()
def fsha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def readz(name,h,member,mh):
    p=inp/name;need(fsha(p)==h,"archive "+name)
    with zipfile.ZipFile(p) as z:
        need(z.testzip() is None,"CRC "+name)
        b=z.read(member);need(sha(b)==mh,"member "+member);return b
def npz(name,h,member,mh):
    with np.load(io.BytesIO(readz(name,h,member,mh)),allow_pickle=False) as a:return dict(a)
def save(stage):
    R["status"]=stage
    (out/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
    print("MD4L_STAGE",stage,flush=True)
def sql(x):return "'"+str(x).replace("'","''")+"'"
def entropy(p):
    z=np.zeros_like(p);np.log(p,out=z,where=p>0)
    return -(p*z).sum(axis=-1)
def main():
    E=npz("v95b.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
    V=npz("v83.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")
    for k in ["row","col","region","regions"]:need(np.array_equal(E[k],V[k]),"native align")
    need(len(E["row"])==167361 and int(E["epsg"])==6933 and E["complete"].all() and E["valid"].all() and (E["count"]>=10).all(),"native support")
    td=readz("traits.zip","d835dc5a244b42ce6ec77a3a4f632d74ee921d1d4134c06eb408e7610a2ac7bf","integrated_digit_ratio.csv","c6173cf3c81147eb442af90a9ff92d24e3b8a3d9cebc4cd1c8c952ec88880d9a")
    T=pd.read_csv(io.BytesIO(td));need(len(T)==169 and T.species.is_unique,"trait roster")
    # Read original PHYLACINE metadata and binary ranges, no name crosswalk.
    ph=inp/"phylacine.zip";need(fsha(ph)=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01","range source")
    masks={};families={};geo=None;bad=[]
    with zipfile.ZipFile(ph) as z:
        need(z.testzip() is None,"range CRC")
        mb=z.read("Data/Ranges/Spatial_metadata.csv")
        m=pd.read_csv(io.BytesIO(mb));m=m.loc[m["Order.1.2"].eq("Chiroptera")].copy()
        m["species"]=m["Binomial.1.2"].str.strip().str.lower().str.replace(" ","_",regex=False)
        need(m.species.is_unique,"metadata names")
        m=m.set_index("species")
        paths={Path(k).stem.lower():k for k in z.namelist() if k.startswith("Data/Ranges/Current/") and k.endswith(".tif")}
        for s in sorted(T.species):
            if s not in m.index or s not in paths:
                bad.append([s,"literal_unmatched"]);continue
            with MemoryFile(z.read(paths[s])) as mem,mem.open() as ds:
                g=(ds.shape,tuple(ds.transform)[:6],ds.crs.to_epsg())
                if geo is None:geo=g
                need(g==geo and g[2]==6933,"range geometry")
                v=ds.read(1,masked=True);need(np.isin(v.compressed(),[0,1]).all(),"binary")
                a=np.asarray(v.filled(0)==1)
            n=int(a.sum())
            if n==0 or n!=m.loc[s,"Number.Cells.Current.Range"]:
                bad.append([s,"zero_or_count_mismatch"]);continue
            f=m.loc[s,"Family.1.2"];need(isinstance(f,str) and f.strip(),"family")
            masks[s]=a;families[s]=f.strip().lower()
    names=list(masks)
    T=T.set_index("species").loc[names].reset_index()
    T["family"]=[families[s] for s in names]
    t=T.log_D3_D5.to_numpy(float);need(np.isfinite(t).all() and t.std()>0,"ratio")
    T["z"]=(t-t.mean())/t.std()
    T.to_csv(out/"range_traits.csv",index=False)
    R["range"]={"admitted":len(names),"families":len(set(families.values())),"excluded":bad,"metadata_sha256":sha(mb),"shape":list(geo[0]),"transform":list(geo[1])}
    # Aggregate native environmental profiles on actual PHYLACINE parents.
    shape,tf,epsg=geo;pT=Affine(*tf);nT=Affine(*E["transform"])
    rr,cc=E["row"].astype(int),E["col"].astype(int)
    xx,yy=nT*(cc+.5,rr+.5);pc,pr=(~pT)*(xx,yy);pr=np.floor(pr).astype(int);pc=np.floor(pc).astype(int)
    need(((pr>=0)&(pr<shape[0])&(pc>=0)&(pc<shape[1])).all(),"parent geometry")
    pars,inv,n=np.unique(np.c_[pr,pc],axis=0,return_inverse=True,return_counts=True)
    need(len(pars)==5469 and int((n>=8).sum())==4076,"parent replay")
    v=V["values"].astype(float);D=E["mean_PAVD"].astype(float);A=5*D.sum(1)
    need(v.shape==(len(rr),11) and np.isfinite(v).all() and (A>0).all() and (D>=0).all(),"profiles")
    frac=5*D/A[:,None];H=entropy(frac)
    need(np.max(abs(np.exp(H)-E["effective_bins"]))<1e-7,"entropy source")
    def mean(a):return np.bincount(inv,weights=a,minlength=len(n))/n
    pm=np.column_stack([mean(frac[:,j]) for j in range(16)])
    js=entropy(pm)-mean(H);need(js.min()>-1e-10,"JSD")
    reg=np.full(len(n),-1,int);regmin=np.full(len(n),127,int);regmax=np.full(len(n),-1,int)
    np.minimum.at(regmin,inv,E["region"]);np.maximum.at(regmax,inv,E["region"])
    reg[regmin==regmax]=regmin[regmin==regmax]
    good=(n>=8)&(reg>=0)
    pool=np.column_stack([masks[s][pars[:,0],pars[:,1]] for s in names])
    lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(*(pT*(pars[:,1]+.5,pars[:,0]+.5)))
    env=pd.DataFrame({"pr":pars[:,0],"pc":pars[:,1],"n_native":n,"region":np.where(reg>=0,E["regions"][np.maximum(reg,0)],"mixed"),
        "lon":lon,"lat":lat,"H":mean(H),"JSD":np.maximum(js,0),"centroid":mean(E["foliage_center_m"]),
        "logPAVD":mean(np.log1p(A)),"pool_n":pool.sum(1),
        **{f"v{j}":mean(v[:,j]) for j in range(11)}})
    env["eligible"]=good
    R["profiles"]={"parents":len(n),"eligible":int(good.sum()),"native":len(rr)}
    # Only measured native cells with eligible parent; require consistency across both grids.
    ni={tuple(k):i for i,k in enumerate(zip(rr,cc))}
    pi={tuple(k):i for i,k in enumerate(pars)}
    nameset=set(names)
    invsrc=json.loads(readz("gbif.zip","9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5","object_inventory.json","14692b344c86a9f392f987924921d2c4cc723483a1669d808192d5003b0a3fae"))
    need(len(invsrc)==8 and sum(x["size"] for x in invsrc)==9077637625,"object inventory")
    urls=[]
    for o in invsrc:
        u="https://gbif-public-data.s3.us-east-1.amazonaws.com/"+quote(o["key"],safe="/=")
        h=requests.head(u,timeout=(15,40));h.raise_for_status()
        need(int(h.headers["Content-Length"])==o["size"] and h.headers["ETag"].strip('"')==o["etag"].strip('"'),"object identity")
        urls.append(u)
    con=duckdb.connect();con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
    cols={v[0].lower():v[0] for v in con.execute("DESCRIBE SELECT * FROM read_parquet("+sql(urls[0])+",hive_partitioning=false)").fetchall()}
    required=set("gbifid datasetkey species specieskey order decimallatitude decimallongitude coordinateuncertaintyinmeters eventdate basisofrecord occurrencestatus hasgeospatialissues license".split())
    need(required<=set(cols),"schema")
    c=lambda k:'"'+cols[k]+'"'
    txt=lambda k:"coalesce(CAST("+c(k)+" AS VARCHAR),'')" if k in cols else "''"
    sp="lower(trim("+txt("species")+"))";date="TRY_CAST("+c("eventdate")+" AS DATE)"
    status="upper(replace("+txt("occurrencestatus")+",' ',''))"
    basis="upper(replace("+txt("basisofrecord")+",' ','_'))"
    context=[k for k in ["occurrenceremarks","behavior","habitat","locality","samplingprotocol","establishmentmeans"] if k in cols]
    need(bool(context),"context schema")
    desc="lower(concat_ws(' ', "+", ".join(txt(k) for k in context)+"))"
    pat=r"\b(captive|captivity|zoo|rehabilitation|roost|roosting|roosts|hibernation|hibernaculum|hibernacula|bat box|batbox|maternity colony|roadkill|road kill|road-kill|carcass|dead bat)\b"
    filters=[c("order")+"='Chiroptera'","regexp_full_match("+sp+", '[a-z]+ [a-z]+')",
        c("decimallatitude")+" BETWEEN -51.6 AND 51.6",c("decimallongitude")+" BETWEEN -180 AND 180",
        c("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 500",date+" BETWEEN DATE '2019-04-17' AND DATE '2023-03-16'",
        status+" IN ('PRESENT','DETECTED')",basis+" IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION')",
        "TRY_CAST("+c("hasgeospatialissues")+" AS BOOLEAN)=false",c("gbifid")+" IS NOT NULL",c("specieskey")+" IS NOT NULL",c("datasetkey")+" IS NOT NULL",
        txt("license")+" IN ('CC0_1_0','CC_BY_4_0','CC_BY_NC_4_0')","NOT regexp_matches("+desc+","+sql(pat)+")"]
    projection=", ".join([txt("gbifid")+" AS id",sp+" AS species",txt("specieskey")+" AS species_key",c("decimallongitude")+" AS lon",
        c("decimallatitude")+" AS lat",txt("datasetkey")+" AS source","year("+date+") AS year"])
    R["filter_sql"]=filters
    proj=Transformer.from_crs(4326,6933,always_xy=True);ids=set();taxkeys={};records=[]
    for i,u in enumerate(urls):
        save("SCAN_"+str(i+1))
        q=con.execute("SELECT "+projection+" FROM read_parquet("+sql(u)+",hive_partitioning=false) WHERE "+" AND ".join(filters)).fetchdf()
        need(len(q)<3000000 and not q.id.duplicated().any() and not ids.intersection(q.id),"record budget/uniqueness")
        ids.update(q.id)
        q["species"]=q.species.str.replace(" ","_",regex=False)
        for s,g in q[q.species.isin(nameset)].groupby("species"):taxkeys.setdefault(s,set()).update(g.species_key)
        x,y=proj.transform(q.lon.to_numpy(),q.lat.to_numpy());need(np.isfinite(x).all() and np.isfinite(y).all(),"coords")
        fx,fy=(~nT)*(x,y);gx,gy=(~pT)*(x,y)
        nc=np.floor(fx).astype(int);nr=np.floor(fy).astype(int);prr=np.floor(gy).astype(int);pcc=np.floor(gx).astype(int)
        native=np.array([ni.get((r,c),-1) for r,c in zip(nr,nc)],dtype=int)
        par=np.array([pi.get((r,c),-1) for r,c in zip(prr,pcc)],dtype=int)
        nm=np.minimum.reduce([fx%1,1-fx%1,fy%1,1-fy%1])*12000
        pmargin=np.minimum(np.minimum(gx%1,1-gx%1)*abs(pT.a),np.minimum(gy%1,1-gy%1)*abs(pT.e))
        ok=(native>=0)&(par>=0)&(nm>=1000)&(pmargin>=1000)
        ii=np.flatnonzero(ok)
        ok[ii]&=good[par[ii]]&(inv[native[ii]]==par[ii])
        a=q.loc[ok,["source","year","species"]].copy();a["parent"]=par[ok]
        records.append(a.groupby(["source","year","parent","species"]).size().rename("records").reset_index())
        R["parts"].append({"part":i+1,"filtered":len(q),"admitted":int(ok.sum()),"measured":int((ok&q.species.isin(nameset)).sum())})
    con.close()
    bad={s for s,k in taxkeys.items() if len(k)!=1};bykey={}
    for s,k in taxkeys.items():
        for key in k:bykey.setdefault(key,set()).add(s)
    for ss in bykey.values():
        if len(ss)>1:bad.update(ss)
    # Keep record denominator including flagged trait taxa, but disallow them as measured taxa.
    eligible=set(names)-bad
    q=pd.concat(records,ignore_index=True).groupby(["source","year","parent","species"]).records.sum().reset_index()
    q["measured"]=q.species.isin(eligible)
    lookup={s:i for i,s in enumerate(names)}
    q["in_range"]=[bool(pool[p,lookup[s]]) if s in eligible else False for p,s in zip(q.parent,q.species)]
    R["records"]={"filtered_unique":len(ids),"admitted_records":int(q.records.sum()),"species_year_incidence":len(q),
        "observed_taxa":q.species.nunique(),"observed_measured_taxa":q.loc[q.measured,"species"].nunique(),"conflicting_measured_names":sorted(bad),
        "out_of_range_measured_records":int(q.loc[q.measured&~q.in_range,"records"].sum()),"providers":q.source.nunique()}
    # Use range reference restricted to globally eligible (nonconflicting) taxa.
    T=T.set_index("species");trait=T.z.to_numpy();fam=T.family.to_numpy()
    allowed=np.array([s in eligible for s in names]);pool=pool&allowed[None,:]
    env["pool_n"]=pool.sum(1)
    # Exact family-count conditional mean pair distance.
    def disp(z):return float(2*np.var(z)*len(z)/(len(z)-1))
    def expected(z,f,obs):
        k={x:int((obs==x).sum()) for x in np.unique(obs)}
        ff=list(k);total=0.;stats={}
        for x in ff:
            a=z[f==x];nn=len(a);kk=k[x];need(nn>=kk,"family count outside pool")
            stats[x]=(float(a.mean()),float(a.var()))
            if kk>1:total+=kk*(kk-1)/2*disp(a)
        for x,y in itertools.combinations(ff,2):
            a,va=stats[x];b,vb=stats[y];total+=k[x]*k[y]*((a-b)**2+va+vb)
        n=len(obs);return total/(n*(n-1)/2)
    # Exhaustive verification on artificial small examples only (unit test, not empirical result).
    z=np.array([.1,.2,1.2,-.2,.5,2.1]);f=np.array(["a"]*3+["b"]*3)
    ex=np.mean([disp(z[list(a)+list(b)]) for a in itertools.combinations(range(3),2) for b in itertools.combinations(range(3,6),1)])
    err=abs(ex-expected(z,f,np.array(["a","a","b"])));need(err<1e-12,"family moment check")
    R["null_unit_error"]=float(err)
    rows=[];attr=[]
    for unit,groupcols in [("pooled",["source","parent"]),("year",["source","parent","year"])]:
        for key,g in q.groupby(groupcols,sort=True):
            source,p=key[:2];yr=int(key[2]) if unit=="year" else 0
            nall=g.species.nunique();ng=g.loc[g.measured,"species"].nunique()
            ing=g.loc[g.in_range].species.unique();nr=len(ing)
            pidx=np.flatnonzero(pool[p]);z=trait[pidx];f=fam[pidx]
            if len(z)<2 or nr<2:continue
            oidx=np.array([lookup[s] for s in sorted(ing)])
            fo=fam[oidx];obs=trait[oidx]
            ee=expected(z,f,fo);d=disp(obs);e0=disp(z)
            nontrivial=any((fo==x).sum()<(f==x).sum() and np.ptp(z[f==x])>1e-12 for x in set(fo))
            rows.append({"unit":unit,"source":source,"parent":int(p),"year":yr,
              "n_recorded":int(nall),"n_measured":int(ng),"n_in_range":int(nr),"records":int(g.records.sum()),
              "coverage":float(nr/nall),"all_measured_in_range":bool(ng==nr),"nontrivial":bool(nontrivial),
              "D":d,"E0":e0,"EF":ee,"Y":d-ee,"family_component":ee-e0,
              **env.iloc[p].to_dict()})
    Df=pd.DataFrame(rows);need(len(Df)>0,"no panels")
    Df["block"]=(Df.pr//4).astype(str)+":"+(Df.pc//4).astype(str)
    # Do not export binomial site list, source record IDs, or exact points.
    Df.to_csv(out/"panels.csv.gz",index=False)
    prim=Df.loc[Df.unit.eq("pooled")&(Df.n_in_range>=3)&(Df.coverage>=.2)&Df.all_measured_in_range&Df.nontrivial]
    def census(g):
        return {"panels":len(g),"parents":g.parent.nunique(),"sources":g.source.nunique(),"blocks":g.block.nunique(),
           "regions":{s:{"panels":len(h),"parents":h.parent.nunique(),"blocks":h.block.nunique(),"sources":h.source.nunique()} for s,h in g.groupby("region")}}
    R["panel_census"]={"candidate":census(Df.loc[Df.unit.eq("pooled")]),"primary":census(prim),"year_candidate":census(Df.loc[Df.unit.eq("year")])}
    R["identity_max_error"]=float(abs(Df.D-Df.E0-Df.family_component-Df.Y).max())
    need(R["identity_max_error"]<1e-10,"decomposition")
    save("RECORDED_PANEL_CENSUS_COMPLETE")
try:main()
except Exception as ex:
    R["error"]=str(ex);save("EXECUTION_STOP");raise
