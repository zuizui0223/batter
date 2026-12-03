"""V105: exact full MDD map support census; NO ecological outcomes."""
import hashlib,io,json,zipfile,sqlite3
from pathlib import Path
import numpy as np,pandas as pd
from macro_fd_v51b_geometry import read_gpkg,periodic_geometry,classify,selftest
from macro_fd_v51a_polygon_source import norm
OUT=Path("v105_full_map");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"ec86f4cab173e5aae1abf21638a1b09a8bc50f4e","scope":"all archived digitizable bat maps; spatial support only, no ecological outcomes"}
PRIMARY=["North_America","East_Asia","South_America","Africa"]
ORIG=[(0,0),(4,0),(0,4),(4,4)]
SOURCES=[("catalog.zip","d6a91f1efc4d30f06c2fc8ddf22d29241422bf015b544337557d708915d2de66","chiroptera_catalog.csv","2b49e39595508ffea6020428b239a3db5f91e1b6246792e77e0bff99312c4db3"),("availability.zip","d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1","macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"),("membership.zip","7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7","macro_fd_v51b_membership.npz","8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e")]
def sha(b):return hashlib.sha256(b).hexdigest()
def ck(a,m):
    if not a:raise ValueError(m)
def save():
    p=OUT/"receipt.tmp"
    p.write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    p.replace(OUT/"receipt.json")
    print("V105_STAGE",R["status"],R.get("completed_taxa",0),flush=True)
def load():
    raw=[]
    for f,pin,member,mh in SOURCES:
        b=Path(f).read_bytes();ck(sha(b)==pin,"archive "+f)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            ck(z.testzip() is None,"CRC "+f);b=z.read(member);ck(sha(b)==mh,"member "+member);raw.append(b)
    c=pd.read_csv(io.BytesIO(raw[0]),keep_default_na=False)
    ck(len(c)==1428 and c.normalized.nunique()==1428 and c.Digitisable.sum()==1426,"catalog census")
    c=c[c.Digitisable].sort_values("normalized").reset_index(drop=True)
    def npd(b):
        with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}
    A=npd(raw[1]);M=npd(raw[2])
    ck(len(A["row"])==167361 and int(A["epsg"])==6933 and tuple(A["shape"])==(965,2881),"native grid")
    ck(sha(np.c_[A["row"],A["col"],A["region"]].astype("<i4").tobytes())==str(M["grid_sha256"])=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","exact native grid")
    ck(len(M["names"])==160 and set(M["names"])<=set(c.normalized),"old roster")
    with zipfile.ZipFile("membership.zip") as z:
        b=z.read("macro_fd_v51b_support_result.json");ck(sha(b)=="c7f22c05567890f6a406355b19eff2beaa8f7a1503b95749d76bc7db075d536b","prior source receipt");old=json.loads(b)
    checks=0
    for g in ["guard24","guard12"]:
        ck(M[g].shape==(160,167361) and set(np.unique(M[g]))=={-1,0,1},"prior map states")
        for ri,r in enumerate(A["regions"]):
            mat=M[g][:,A["region"]==ri]
            for j,s in enumerate(M["names"]):
                val={k:int((mat[j]==v).sum()) for k,v in [("inside",1),("outside",-1),("ambiguous",0)]}
                ck(val==old["geometry_audit"][s]["cell_membership_counts"][g[-2:]][r],"original membership census");checks+=3
    R["prior_membership_checks"]=checks
    R["regions"]={str(r):int((A["region"]==i).sum()) for i,r in enumerate(A["regions"])}
    return c,A,M,old
def source(c):
    p=Path("v51a_source.gpkg");d=json.loads(Path("macro_fd_v51a_result.json").read_text())
    ck(d["status"]=="SOURCE_SCHEMA_COMPLETE","original source acquisition")
    ck(p.stat().st_size==6393184256 and d["archive_receipt"]["sha256"]=="4657ad9fb91741405e5ae56ff72561aa23a834ac6a5c677d7e3c3790a6598392","source archive identity")
    ck(d["geopackage_receipt"]["sha256"]=="3ae3fea1fd3c8d94828113f6263fa203bcdea22fd16053326e4b5df17f7500f7" and d["geopackage_receipt"]["crc_verified"],"source extraction identity")
    # Rehash extracted bytes rather than rely on receipt alone.
    with p.open("rb") as f:ck(hashlib.file_digest(f,"sha256").hexdigest()==d["geopackage_receipt"]["sha256"],"source geopackage SHA256")
    Path("MDD_Chiroptera.zip").unlink(missing_ok=True)
    db=sqlite3.connect(p.resolve().as_uri()+"?mode=ro",uri=True)
    ck(db.execute("SELECT table_name,geometry_type_name,srs_id FROM gpkg_geometry_columns").fetchall()==[("MDD_Chiroptera","MULTIPOLYGON",4326)],"source geometry schema")
    rows=db.execute('SELECT fid,sciname,"order",family FROM MDD_Chiroptera').fetchall()
    ck(len(rows)==1426 and len({r[0] for r in rows})==1426 and len({norm(r[1]) for r in rows})==1426,"one feature per catalog taxon")
    index={norm(s):(fid,norm(order),str(fa).strip().casefold()) for fid,s,order,fa in rows}
    ck(set(index)==set(c.normalized),"exact geometry/catalog names")
    ck(all(index[r.normalized][1]=="chiroptera" and index[r.normalized][2]==r.Family.strip().casefold() for r in c.itertuples()),"catalog geometry family/order")
    R["source"]={"geometry_features":1426,"exact_names":1426,"exact_families":1426,"archive_sha256":d["archive_receipt"]["sha256"],"geopackage_sha256":d["geopackage_receipt"]["sha256"],"license":d["record"]["license"]}
    return db,index
def geometry(db,fid,x,y):
    hit=db.execute("SELECT geom FROM MDD_Chiroptera WHERE fid=?",(fid,)).fetchall()
    ck(len(hit)==1 and hit[0][0] is not None,"geometry blob")
    g,audit=periodic_geometry([read_gpkg(hit[0][0])])
    a,b=classify(g,x,y)
    return a,b,audit
def support(A,a,b):
    rows=[]
    for i,r in enumerate(A["regions"]):
        ix=np.flatnonzero(A["region"]==i);rr=A["row"][ix];cc=A["col"][ix];counts=[]
        for guard,labels in [("guard24",a),("guard12",b)]:
            m=labels[ix];inside=m==1;n=int(inside.sum());counts.append(n)
            for g in (8,16):
                for sr,sc in ORIG:
                    t=((rr[inside]+sr)//g)*10000+(cc[inside]+sc)//g
                    _,ct=np.unique(t,return_counts=True)
                    nt=len(ct);multi=int((ct>=2).sum());mass=int(ct[ct>=2].sum())
                    rows.append({"region":str(r),"guard":guard,"grain":g,"shift_r":sr,"shift_c":sc,"inside_cells":n,"outside_cells":int((m==-1).sum()),"ambiguous_cells":int((m==0).sum()),"tiles":nt,"multi_tiles":multi,"nonsingle_cells":mass,"passed":bool(n>=100 and nt>=(10 if g==8 else 5) and multi>=5 and 5*mass>=4*n)})
    return rows
def main():
    selftest();c,A,M,old=load()
    R["status"]="SOURCE_REPLAY";save();db,index=source(c)
    t=A["transform"];x=t[2]+(A["col"]+.5)*t[0];y=t[5]+(A["row"]+.5)*t[4];oldix={s:i for i,s in enumerate(M["names"])}
    names=c.normalized.to_numpy(str);n=len(names);ncell=len(x)
    m24=np.full((n,ncell),-2,np.int8);m12=m24.copy();areas=np.full(n,np.nan);done=np.zeros(n,bool)
    checknames=sorted(oldix)[:4]+sorted(oldix)[-4:]
    for s in checknames:
        j=oldix[s];a,b,aud=geometry(db,index[s][0],x,y)
        ck(np.array_equal(a,M["guard24"][j]) and np.array_equal(b,M["guard12"][j]),"original geometry replay "+s)
        ck(np.isclose(aud["global_native_area_km2"],old["geometry_audit"][s]["global_native_area_km2"],rtol=1e-9,atol=0),"original area replay "+s)
    R["old_geometry_replayed"]=checknames
    allrows=[];tax=[];errors=[];R["status"]="CENSUS";save()
    for j,s in enumerate(names):
        row=c.iloc[j];prev=s in oldix
        try:
            if prev:
                k=oldix[s];a,b=M["guard24"][k],M["guard12"][k];aud=old["geometry_audit"][s]
            else:a,b,aud=geometry(db,index[s][0],x,y)
            ck(a.shape==b.shape==(ncell,) and np.isin(a,[-1,0,1]).all() and np.isin(b,[-1,0,1]).all() and ((a==0)|(a==b)).all(),"classified state integrity")
            m24[j]=a;m12[j]=b;areas[j]=aud["global_native_area_km2"];done[j]=True
            q=support(A,a,b)
            allrows.extend({"species":s,"family":row.Family,"genus":row.Genus,"original_intake":prev,**r} for r in q)
            tax.append({"species":s,"family":row.Family,"genus":row.Genus,"original_intake":prev,"status":"REUSED_EXACT" if prev else "CLASSIFIED","global_map_area_km2":areas[j],"source_parts":aud["source_parts"],"repaired_parts":aud["repaired_parts"],"repair_area_relative_abs":aud["repair_area_relative_abs"]})
        except (AssertionError,ValueError) as e:
            if prev:raise
            m24[j]=-2;m12[j]=-2;areas[j]=np.nan;done[j]=False
            errors.append({"species":s,"error_type":type(e).__name__,"validation":str(e)[:220]})
            tax.append({"species":s,"family":row.Family,"genus":row.Genus,"original_intake":False,"status":"UNRESOLVED_GEOMETRY","global_map_area_km2":None})
        if (j+1)%25==0 or j+1==n:
            R.update(completed_taxa=j+1,classified_taxa=int(done.sum()),unresolved_taxa=len(errors));pd.DataFrame(tax).to_csv(OUT/"taxon_census.csv",index=False);pd.DataFrame(allrows).to_csv(OUT/"support_designs.csv.gz",index=False,compression="gzip");(OUT/"geometry_errors.json").write_text(json.dumps(errors,indent=2)+"\n");save()
    db.close()
    d=pd.DataFrame(allrows);ck(len(d)==int(done.sum())*6*16,"complete support setting count")
    groups=d.groupby(["region","species","family","genus","original_intake"],as_index=False).agg(any_positive=("inside_cells",lambda x:bool((x>0).any())),min_cells=("inside_cells","min"),max_cells=("inside_cells","max"),common=("passed","all"))
    groups.to_csv(OUT/"species_region_support.csv",index=False)
    q=groups[groups.original_intake & groups.region.isin(PRIMARY)];ck(len(q)==640 and int(q.common.sum())==125 and q[q.common].species.nunique()==106,"original V97 cohort replay")
    ck(q.groupby("region").common.sum().to_dict()=={"Africa":34,"East_Asia":34,"North_America":33,"South_America":24},"original regional cohort replay")
    reg=[]
    for r,g in groups.groupby("region"):
        z=g[g.common]
        reg.append({"region":r,"processed_species":len(g),"positive_species":int(g.any_positive.sum()),"admitted_species":len(z),"admitted_families":z.family.nunique(),"admitted_genera":z.genus.nunique(),"original_admitted":int(z.original_intake.sum()),"new_admitted":int((~z.original_intake).sum())})
    pd.DataFrame(reg).to_csv(OUT/"regional_support.csv",index=False)
    primary=groups[groups.region.isin(PRIMARY)&groups.common];kept=set(primary.species)
    f=c.assign(classified=c.normalized.isin(set(names[done])),admitted=c.normalized.isin(kept),original=c.normalized.isin(oldix)).groupby("Family",as_index=False).agg(catalog=("normalized","size"),classified=("classified","sum"),admitted=("admitted","sum"),original_intake=("original","sum"))
    f.to_csv(OUT/"family_support.csv",index=False)
    # Derived ternary classification cache: unresolved rows deliberately omitted.
    np.savez_compressed(OUT/"derived_membership.npz",names=names[done],guard24=m24[done],guard12=m12[done],global_area_km2=areas[done],grid_sha256=M["grid_sha256"],source_doi=np.array("10.5281/zenodo.6644198"))
    R.update(status="FULL_SUPPORT_CENSUS_COMPLETE" if done.all() else "PARTIAL_GEOMETRY_STOP",processed=int(done.sum()),unresolved=errors,regional_support=reg,primary={"rows":len(primary),"species":len(kept),"families":primary.family.nunique(),"genera":primary.genus.nunique(),"original_rows":int(primary.original_intake.sum()),"new_rows":int((~primary.original_intake).sum()),"new_species":len(kept-set(oldix))},original_replay={"species":106,"rows":125},output_sha256={p.name:sha(p.read_bytes()) for p in OUT.iterdir() if p.is_file() and p.name not in ["receipt.json","receipt.tmp"]})
    save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200] if isinstance(e,(ValueError,AssertionError)) else None);save();raise
