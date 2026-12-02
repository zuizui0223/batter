"""V49c exact-range coverage extension. Aggregate outputs only; no raw location export."""
from pathlib import Path
from collections import defaultdict
import hashlib,io,itertools,json,os,shutil,sqlite3,subprocess,sys,zipfile,zlib
import numpy as np,pandas as pd,requests
import macro_fd_v49_contextual_structure as v
sys.path.insert(0,str(Path("geometry_archive/prospective/macro_community_fd").resolve()))
from macro_fd_v51b_geometry import read_gpkg,periodic_geometry,classify,selftest as geometry_test
OUT=Path("macro_fd_v49c_result.json")
TMP=Path("v49c_inputs")
ARCHIVES={
 15364781861:("v49.zip","577541a90b73e8a093acdd02cb49b69d4798738d6f88d2e3f20c97286334ce05",2*1024**2),
 15012939978:("environment.zip","afca6bf11fe5a75d7638a49de73b2cba1874e75d8cb24ed3f65c28957f25650a",20*1024**2),
 15012136742:("flags.zip","053567fa0cc43993aec472a3c5bc966a2c6df5306767e66ff6d65f826a7cf900",2*1024**2),
 15010764600:("holdout.zip","4ce5c239b1ad442d83b4861b899c504e40dfb02bb1a0c5e9ef335a650b34460c",2*1024**2),
 15431971976:("membership.zip","7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7",4*1024**2),
 15396445256:("availability.zip","d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1",2*1024**2)}
MEMBERS={"macro_fd_v49_result.json":"91ff65327919757847abab0396b0705026bb2c3bc65b291d78dc78f8fc54e621",
 "macro_fd_v51b_membership.npz":"8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e",
 "macro_fd_v51b_availability.npz":"885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"}
POLY_MD5="3ecf49e018f4ab9654e22258776076fc"
POLY_SHA="4657ad9fb91741405e5ae56ff72561aa23a834ac6a5c677d7e3c3790a6598392"
GPKG_SHA="3ae3fea1fd3c8d94828113f6263fa203bcdea22fd16053326e4b5df17f7500f7"
GRID_SHA="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f"
def sha(x):return hashlib.sha256(x).hexdigest()
def norm(x):return "_".join(str(x).replace("_"," ").strip().casefold().split())
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x.tolist() if isinstance(x,np.ndarray) else str(x))+"\n")
    print("V49C_STAGE",o["status"],flush=True)
def get(url,path,cap,rec,headers=None,expected=None):
    h=hashlib.sha256();m=hashlib.md5();n=0
    with requests.get(url,headers=headers or {"User-Agent":"batter-pinned-data-audit/1.0"},stream=True,timeout=(30,120)) as r:
        rec["http"]=r.status_code
        r.raise_for_status()
        with path.open("wb") as f:
            for b in r.iter_content(1024**2):
                n+=len(b);assert n<=cap,"transfer cap"
                f.write(b);h.update(b);m.update(b)
                if cap>10**9 and n//(256*1024**2)!=(n-len(b))//(256*1024**2):print("V49C_DOWNLOAD_BYTES",n,flush=True)
    if expected is not None:assert n==expected
    rec.update(bytes=n,sha256=h.hexdigest(),md5=m.hexdigest())
def sources(o):
    z=[]
    for id,(fn,h,cap) in ARCHIVES.items():
        p=TMP/fn;r={}
        get(f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{id}/zip",p,cap,r,{"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
        assert r["sha256"]==h
        f=zipfile.ZipFile(p);assert f.testzip() is None;z.append(f)
        o.setdefault("archives",{})[str(id)]=r
    def member(n):
        hit=[a for a in z if n in a.namelist()];assert len(hit)==1,n
        raw=hit[0].read(n)
        if n in MEMBERS:assert sha(raw)==MEMBERS[n],n
        return raw
    for path,h in v.PINS.items():
        p=Path(path);p.parent.mkdir(exist_ok=True);raw=member(p.name);assert sha(raw)==h;p.write_bytes(raw)
    old=json.loads(member("macro_fd_v49_result.json"))
    with np.load(io.BytesIO(member("macro_fd_v51b_membership.npz")),allow_pickle=False) as x:
        nm=x["names"].tolist();m24=x["guard24"].copy();m12=x["guard12"].copy();gs=str(x["grid_sha256"])
    with np.load(io.BytesIO(member("macro_fd_v51b_availability.npz")),allow_pickle=False) as x:
        row=x["row"].copy();col=x["col"].copy();region=x["region"].copy();t=x["transform"].copy();shape=x["shape"].copy();regs=x["regions"].tolist();assert int(x["epsg"])==6933
    for f in z:f.close()
    assert m24.shape==m12.shape==(160,167361) and len(set(nm))==160
    assert sha(np.c_[row,col,region].astype("<i4").tobytes())==gs==GRID_SHA
    assert t[0]==12000 and t[4]==-12000 and t[1]==t[3]==0
    return old,nm,m24,m12,row,col,region,t,shape,regs
def support(d,m,gb):
    return {"pairs":int(m.sum()),"blocks":len(set(gb[d["gi"][m]])),"providers":len(set(d["source"][m])),"taxa":len(v.taxa(d,m)),"cells":len(set(np.r_[d["ca"][m],d["cb"][m]]))}
def weight(d,m,gb):
    gi=d["gi"][m];b=gb[gi];gn=np.bincount(gi,minlength=d["ng"]);bc=np.bincount(gb[gn>0],minlength=int(gb.max())+1)
    w=1./(len(set(b))*bc[b]*gn[gi]);assert np.isclose(w.sum(),1);return w
def prep(o):
    old,nm,m24,m12,row,col,region,t,shape,regs=sources(o)
    a,_,roster,ctx=v.prepare({})
    assert len(a)==5361 and a.screened_records.sum()==20634 and roster==old["source_support"]["roster"]
    # Reconstruct exact pair sample with V49's frozen implementation.
    d=v.pairs(a,roster,ctx);assert v.support(d,v.allm(d))==old["pair_support"]["primary"]
    cells=a[v.K+v.FEAT].copy();cells[v.FEAT]=cells[v.FEAT].apply(pd.to_numeric,errors="raise")
    cells=cells.drop_duplicates().sort_values(v.K).reset_index(drop=True);assert not cells.duplicated(v.K).any()
    assert np.array_equal(cells[v.FEAT].to_numpy(float),d["raw"])
    names=[]
    for k in roster:
        s=a.loc[a.species_key==k];n=sorted(set(s.species.map(norm)));nn=sorted(set(s.source_name.map(norm)));assert len(n)==1 and n==nn;names.append(n[0])
    si=np.array([nm.index(n) if n in nm else -1 for n in names]);assert (si>=0).sum()==14
    d["source"]=d["sources"];d["group_blocks"]=d["blocks"][d["gb"]];d["names"]=names
    # Method metadata is an audit, never used as standardized effort.
    f=v.read("observation/source_cell_year_observation_flags.csv.gz")
    a=a.merge(f[v.JOIN+["flag_acoustic_context","flag_capture_context"]],on=v.JOIN,validate="one_to_one")
    a["method"]=np.where(a.flag_acoustic_context.eq(a.records)&a.flag_capture_context.eq(0)&a.flag_roost_context.eq(0),1,np.where(a.flag_capture_context.eq(a.records)&a.flag_acoustic_context.eq(0)&a.flag_roost_context.eq(0),2,0))
    a=a.merge(cells[v.K].assign(cell_index=np.arange(len(cells))),on=v.K,validate="many_to_one")
    kk=["species_key","cell_index",*v.G];ag=a.groupby(kk).method.agg(["min","max"]).reset_index();ag["method"]=np.where(ag["min"]==ag["max"],ag["min"],0)
    # Group order is exactly V49's source/year/block then sorted species pair.
    group_keys=[]
    for key,h in ag.groupby(v.G,sort=True):
        by={s:set(w.cell_index) for s,w in h.groupby("species_key",sort=True)}
        for s,u in itertools.combinations(sorted(by),2):
            if len(by[s])==len(by[u])==1 and by[s]==by[u]:continue
            group_keys.append(key)
    assert len(group_keys)==d["ng"]
    ml={tuple(z[:-1]):int(z[-1]) for z in ag[kk+["method"]].itertuples(index=False,name=None)}
    d["methods"]=np.array([(ml[(roster[s],int(c),*group_keys[g])],ml[(roster[u],int(e),*group_keys[g])]) for s,u,c,e,g in zip(d["sa"],d["sb"],d["ca"],d["cb"],d["gi"])],dtype=np.int8)
    # Existing full-containment rule (same projected 12km cell).
    grid=np.full(tuple(shape),-1,int);grid[row,col]=np.arange(len(row));x=cells.cell_x.to_numpy()*1000.;y=cells.cell_y.to_numpy()*1000.
    c0=np.floor((x-t[2])/12000).astype(int);c1=np.floor((x+1000-1e-6-t[2])/12000).astype(int)
    r0=np.floor((t[5]-y-1000)/12000).astype(int);r1=np.floor((t[5]-y-1e-6)/12000).astype(int)
    whole=(c0==c1)&(r0==r1)&(c0>=0)&(r0>=0)&(c0<shape[1])&(r0<shape[0]);ci=np.full(len(cells),-1,int);ci[whole]=grid[r0[whole],c0[whole]]
    q=ci>=0;euro=np.zeros(len(cells),bool);euro[q]=region[ci[q]]==regs.index("Europe");ci[~euro]=-1
    rc,inv=np.unique(np.c_[r0[whole],c0[whole]],axis=0,return_inverse=True)
    native=np.full(len(cells),-1,int);native[whole]=inv
    d["native_old"]=ci;d["native"]=native;d["whole"]=whole
    d["taxmatch"]=si>=0
    d["mapped_old"]=(ci[d["ca"]]>=0)&(ci[d["cb"]]>=0)&(si[d["sa"]]>=0)&(si[d["sb"]]>=0)
    d["mapped"]=(native[d["ca"]]>=0)&(native[d["cb"]]>=0)&(si[d["sa"]]>=0)&(si[d["sb"]]>=0)
    assert (len(cells),int(whole.sum()),int((ci>=0).sum()),int(d["mapped_old"].sum()),int(d["mapped"].sum()))==(2413,2030,739,6945,39381)
    def pair_membership(M,lookup,ids,mapped):
        z=np.zeros((d["n"],4),np.int8);p=np.flatnonzero(mapped);s=ids[d["sa"][p]];u=ids[d["sb"][p]];c=lookup[d["ca"][p]];e=lookup[d["cb"][p]]
        z[p]=np.c_[M[s,c],M[u,e],M[s,e],M[u,c]];return z
    oldm={k:pair_membership(M,ci,si,d["mapped_old"]) for k,M in [("guard24",m24),("guard12",m12)]}
    assert (int((oldm["guard24"]!=0).all(1).sum()),int((oldm["guard24"]==1).all(1).sum()),int((oldm["guard12"]!=0).all(1).sum()),int((oldm["guard12"]==1).all(1).sum()))==(6223,5875,6528,6166)
    o["replay"]={"pair_support":v.support(d,v.allm(d)),"candidate_cells":len(cells),"whole_native_cells":int(whole.sum()),"unique_native_centers":len(rc),"old_forest_mapped_1km_cells":int((ci>=0).sum()),"old_mapped_pairs":int(d["mapped_old"].sum()),"old_reciprocal24":5875,"old_reciprocal12":6166,"exact_taxa":[n for n,i in zip(names,si) if i>=0],"excluded_taxa":[n for n,i in zip(names,si) if i<0]}
    return d,rc,t,si,m24,m12,oldm,pair_membership
def acquire_geometry(o):
    r={};p=TMP/"catalog.json"
    get("https://zenodo.org/api/records/6644198",p,4*1024**2,r)
    o["catalog"]=r;j=json.loads(p.read_text());assert j["id"]==6644198 and j["doi"]=="10.5281/zenodo.6644198"
    hit=[f for f in j["files"] if f["key"]=="MDD_Chiroptera.zip"];assert len(hit)==1
    f=hit[0];size=int(f["size"]);assert f["checksum"]=="md5:"+POLY_MD5 and 0<size<=int(3.5*1024**3)
    assert shutil.disk_usage(".").free>size+6393184256+1024**3,"disk budget"
    r={};o["polygon_archive"]=r;p=TMP/"MDD_Chiroptera.zip";url=f["links"].get("self") or f["links"].get("download") or f["links"].get("content")
    assert url.startswith("https://zenodo.org/")
    o["status"]="DOWNLOAD_MDD";save(o);get(url,p,size,r,expected=size)
    assert r["sha256"]==POLY_SHA and r["md5"]==POLY_MD5
    o["status"]="EXTRACT_MDD";save(o)
    with zipfile.ZipFile(p) as z:
        member=z.getinfo("Chiroptera/MDD_Chiroptera.gpkg")
        assert member.file_size==6393184256 and member.compress_size==2863006779 and member.CRC==0xfbc6a3aa
    exe=shutil.which("7zz") or shutil.which("7z");assert exe
    q=TMP/"source.gpkg";h=hashlib.sha256();crc=0;n=0
    with q.open("wb") as out,(TMP/"extract_stderr.txt").open("wb") as err:
        proc=subprocess.Popen([exe,"x","-so","-bd","-bsp0","-bse2",str(p),member.filename],stdout=subprocess.PIPE,stderr=err)
        try:
            with proc.stdout as src:
                while b:=src.read(1024**2):
                    n+=len(b);assert n<=member.file_size;h.update(b);crc=zlib.crc32(b,crc);out.write(b)
            ret=proc.wait(timeout=60)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
    assert ret==0 and n==member.file_size==q.stat().st_size and crc==member.CRC and h.hexdigest()==GPKG_SHA
    o["gpkg"]={"bytes":n,"sha256":h.hexdigest(),"crc32":f"{crc:08x}","extract_exit":ret};p.unlink()
    o["status"]="MDD_VERIFIED";save(o);return q
def classification(o,d,rc,t,si,m24,m12,q):
    x=t[2]+(rc[:,1]+.5)*t[0];y=t[5]+(rc[:,0]+.5)*t[4]
    g24=np.zeros((d["ns"],len(rc)),np.int8);g12=np.zeros_like(g24)
    with sqlite3.connect(q.resolve().as_uri()+"?mode=ro",uri=True) as db:
        assert db.execute("SELECT table_name,geometry_type_name,srs_id FROM gpkg_geometry_columns").fetchall()==[("MDD_Chiroptera","MULTIPOLYGON",4326)]
        rows=db.execute('SELECT fid,sciname,"order" FROM MDD_Chiroptera').fetchall();assert len(rows)==len({r[0] for r in rows})==1426
        index=defaultdict(list)
        for fid,name,order in rows:
            if norm(name) in d["names"]:assert norm(order)=="chiroptera";index[norm(name)].append(fid)
        o["geometry"]={}
        for i,s in enumerate(d["names"]):
            if si[i]<0:continue
            assert s in index
            gg=[read_gpkg(db.execute("SELECT geom FROM MDD_Chiroptera WHERE fid=?",(fid,)).fetchone()[0]) for fid in index[s]]
            g,audit=periodic_geometry(gg);del gg
            g24[i],g12[i]=classify(g,x,y);del g
            old=d["native_old"]>=0;u=d["native"][old];j=d["native_old"][old]
            err24=int(np.sum(g24[i,u]!=m24[si[i],j]));err12=int(np.sum(g12[i,u]!=m12[si[i],j]))
            o["geometry"][s]={"features":len(index[s]),"audit":audit,"existing_membership_mismatches24":err24,"existing_membership_mismatches12":err12,"counts24":dict(zip(["outside","ambiguous","inside"],np.bincount(g24[i]+1,minlength=3).tolist())),"counts12":dict(zip(["outside","ambiguous","inside"],np.bincount(g12[i]+1,minlength=3).tolist()))}
            assert err24==err12==0,(s,err24,err12)
            o["status"]="CLASSIFIED_"+s;save(o)
    return g24,g12
def census(d,bi,S):
    w=weight(d,v.allm(d),bi);res=d["mapped"]&(S!=0).all(1);own=(S[:,:2]==1).all(1);swap=(S[:,2:]==1).all(1);rec=res&own&swap
    cats={"both":rec,"own_only":res&own&~swap,"swap_only":res&swap&~own,"neither":res&~own&~swap,"unresolved":d["mapped"]&~res,"unmapped":~d["mapped"]}
    assert np.all(np.sum(list(cats.values()),axis=0)==1)
    a={k:{**support(d,m,bi),"original_weight_fraction":float(w[m].sum())} for k,m in cats.items()}
    a["resolved"]=support(d,res,bi);a["same_native_reciprocal"]=support(d,rec&(d["native"][d["ca"]]==d["native"][d["cb"]]),bi)
    a["recorded_endpoint_mapped_outside_fraction_given_resolved"]=float(np.average((S[res,:2]==-1).mean(1),weights=w[res])) if res.any() else None
    a["one_way_observed_feasible_fraction"]=float(w[cats["own_only"]].sum()/w[cats["own_only"]|cats["swap_only"]].sum()) if (cats["own_only"]|cats["swap_only"]).any() else None
    a["method_support"]={}
    for k,n in [(1,"acoustic"),(2,"capture")]:
        m=rec&(d["methods"]==k).all(1);a["method_support"][n]=support(d,m,bi);cnt=np.bincount(np.r_[d["sa"][m],d["sb"][m]],minlength=d["ns"]);a["method_support"][n]["species_ge5_pairs"]=int((cnt>=5).sum())
    return a
def predict(d,tr,te,gb):
    # Exact V49b N/B/V design, fixed penalty and training-only endpoint scaling.
    from scipy.sparse import csr_matrix
    scale=d["raw"][np.unique(np.r_[d["ca"][tr],d["cb"][tr]])].std(0);scale[scale<=1e-12]=1
    def xmat(m):
        V=(d["raw"][d["ca"][m]]-d["raw"][d["cb"][m]])/scale;n=len(V);p=len(v.FEAT);j=np.arange(p)[None,:]
        cols=np.column_stack([d["sa"][m,None]*p+j,d["sb"][m,None]*p+j])
        return csr_matrix((np.column_stack([V,-V]).ravel(),(np.repeat(np.arange(n),2*p),cols.ravel())),shape=(n,p*d["ns"]))
    X=xmat(tr);Y=xmat(te);w=weight(d,tr,gb);sc=[np.full(int(te.sum()),-np.log(2))]
    for cols in [(np.arange(d["ns"])[:,None]*len(v.FEAT)+np.arange(len(v.BASE))[None,:]).ravel(),np.arange(X.shape[1])]:
        sc.append(v.score_fit(X[:,cols],Y[:,cols],w))
    return np.column_stack(sc)
def evaluate(d,cohort,resolved,grain,strict,train_all=False,support_only=False):
    unique,gb=np.unique(d["group_blocks"]//grain,axis=0,return_inverse=True);gb=gb.ravel();blocks=gb[d["gi"]]
    order=sorted(range(len(unique)),key=lambda k:sha(repr(tuple(map(int,unique[k]))).encode()));bm=np.empty(len(unique),int);bm[order]=np.arange(len(unique))%5;bf=bm[blocks]
    src=sorted(set(d["source"]),key=lambda k:sha(k.encode()));sm={s:i%5 for i,s in enumerate(src)};sf=np.array([sm[s] for s in d["source"]])
    folds=[];covered=np.zeros(d["n"],bool);admitted=[]
    for k,l in itertools.product(range(5),range(5) if strict else [None]):
        te0=cohort&(bf==k)&((sf==l) if strict else True);tr=(resolved if train_all else cohort)&(bf!=k)&((sf!=l) if strict else True);use=v.taxa(d,tr)
        te=te0&np.isin(d["sa"],list(use))&np.isin(d["sb"],list(use))
        a,b,c=support(d,tr,gb),support(d,te0,gb),support(d,te,gb);ret=c["pairs"]/max(1,b["pairs"])
        ok=a["pairs"]>=1000 and a["blocks"]>=10 and a["taxa"]>=8 and c["pairs"]>=(50 if strict else 100) and c["blocks"]>=(2 if strict else 3) and c["taxa"]>=(3 if strict else 5) and ret>=.8
        info={"fold":k,"source_fold":l,"train":a,"test_before":b,"test":c,"retained":ret,"admitted":bool(ok)};folds.append(info)
        if not ok:continue
        assert not set(blocks[tr])&set(blocks[te]) and not set(np.r_[d["ca"][tr],d["cb"][tr]])&set(np.r_[d["ca"][te],d["cb"][te]])
        if strict:assert not set(d["source"][tr])&set(d["source"][te])
        assert not np.any(covered&te);covered|=te;admitted.append((tr,te,info))
    sup=support(d,covered,gb);frac=covered.sum()/max(1,cohort.sum())
    o={"support":sup,"coverage":float(frac),"folds":folds,"admitted_folds":len(admitted),"test_mask_sha256":sha(covered.tobytes())}
    if sup["pairs"]<1000 or sup["blocks"]<15 or sup["taxa"]<10 or sup["providers"]<10 or frac<.7 or len(admitted)<(10 if strict else 5):
        o["status"]="SUPPORT_STOP";return o
    if support_only:o["status"]="SUPPORT_ONLY_ADMITTED";return o
    sc=np.full((d["n"],3),np.nan);fs=[]
    for tr,te,info in admitted:
        sc[te]=predict(d,tr,te,gb);s=weight(d,te,gb)@sc[te];info["scores"]=dict(zip(["N","B","V"],s.tolist()));info["gain"]=float(s[2]-s[1]);fs.append(info["gain"])
    w=weight(d,covered,gb);bb=blocks[covered];n=int(gb.max())+1;den=np.bincount(bb,weights=w,minlength=n);live=den>0
    s=np.column_stack([np.bincount(bb,weights=w*sc[covered,k],minlength=n)[live]/den[live] for k in range(3)])
    mean=w@sc[covered];assert np.allclose(mean,s.mean(0));g=s[:,2]-s[:,1];omit=(g.sum()-g)/(len(g)-1);rng=np.random.default_rng(20261202)
    interval=np.quantile(g[rng.integers(0,len(g),(9999,len(g)))].mean(1),[.025,.975]).tolist()
    good=mean[2]>mean[1] and mean[2]>mean[0] and (g>0).mean()>=.6 and np.mean(np.array(fs)>0)>=.8 and omit.min()>0 and interval[0]>0
    o.update(status="SCORED",scores=dict(zip(["N","B","V"],mean.tolist())),V_minus_B=float(mean[2]-mean[1]),V_minus_N=float(mean[2]-mean[0]),positive_blocks=int((g>0).sum()),scored_blocks=len(g),positive_folds=int(np.sum(np.array(fs)>0)),delete_one_block_range=[float(omit.min()),float(omit.max())],conditional_block_bootstrap_95=interval,anonymous_block_gains=g.tolist(),**{"pass":bool(good)})
    return o
def main():
    TMP.mkdir(exist_ok=True)
    o={"status":"START","protocol":"469bea475c91231b0596726da296465232758fda","limits":["same V49 snapshot, not independent replication","12km center mapped membership, not 1km actual absence","GVSM R50 predicted, not flight capacity or altitude","recorded label allocation, not calibrated occurrence/detection"]}
    try:
        geometry_test();d,rc,t,si,m24,m12,oldm,pair_membership=prep(o)
        bi=d["gb"]
        o["status"]="EXACT_SUPPORT_REPLAY";save(o)
        # Verify original reciprocal design support before source acquisition.
        for g,S in oldm.items():
            res=d["mapped_old"]&(S!=0).all(1);rec=res&(S==1).all(1)
            for name,grain,strict in [("spatial200",1,False),("spatial400",2,False),("strict200",1,True)]:
                z=evaluate(d,rec,res,grain,strict,support_only=True)
                assert z["status"]=="SUPPORT_STOP"
                o.setdefault("previous_support_replay",{})[g+"_"+name]={k:z[k] for k in ["status","support","coverage","admitted_folds"]}
        q=acquire_geometry(o)
        g24,g12=classification(o,d,rc,t,si,m24,m12,q)
        new={k:pair_membership(M,d["native"],np.arange(d["ns"]),d["mapped"]) for k,M in [("guard24",g24),("guard12",g12)]}
        assert all(np.array_equal(new[k][d["mapped_old"]],oldm[k][d["mapped_old"]]) for k in oldm)
        o["census"]={k:census(d,bi,S) for k,S in new.items()}
        o["status"]="EXTENDED_SUPPORT_VERIFIED";save(o)
        o["tests"]={}
        for guard,S in new.items():
            resolved=d["mapped"]&(S!=0).all(1);rec=resolved&(S==1).all(1);same=rec&(d["native"][d["ca"]]==d["native"][d["cb"]])
            for label,m in [("resolved",resolved),("reciprocal",rec),("same_native_reciprocal",same)]:
                for tag,g,s in [("spatial200",1,False),("spatial400",2,False),("strict200",1,True)]:
                    k=f"{guard}_{label}_{tag}";r=evaluate(d,m,resolved,g,s);o["tests"][k]=r
                    print("V49C_TEST",k,r["status"],{k:r[k] for k in ["support","coverage","V_minus_B","V_minus_N","positive_blocks","pass"] if k in r},flush=True);save(o)
                    if label=="reciprocal" and r["status"]=="SCORED":
                        k2=k+"_train_resolved";z=evaluate(d,m,resolved,g,s,True);z["identical_test_support"]=z["test_mask_sha256"]==r["test_mask_sha256"];o["tests"][k2]=z;save(o)
        o["primary_pass"]=all(o["tests"]["guard24_reciprocal_"+k].get("pass",False) for k in ["spatial200","spatial400","strict200"])
        o["status"]="COMPLETE";save(o)
    except Exception as e:
        o.update(last_status=o["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:300]);save(o);raise
if __name__=="__main__":main()
