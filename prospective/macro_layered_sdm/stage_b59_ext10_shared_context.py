"""EXT10: matched shared versus independent observation contexts; macro pair-support only."""
import io,json,zipfile,hashlib,sys,itertools,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import binom
from scipy.special import logsumexp
import rasterio
from affine import Affine
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(x,msg):
    if not bool(x):raise ValueError(msg)
def sha(x):return hashlib.sha256(x).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
def emit(k,x):print(k,json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)),flush=True)
def readz(f,pin,ns):
    raw=(ROOT/f).read_bytes();req(sha(raw)==pin,f+" archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,f+" CRC");out={}
        for n in ns:
            h=[a for a in z.namelist() if a.endswith(n)];req(len(h)==1,f+" "+n);out[n]=z.read(h[0])
        return out
def csv(raw,**kw):return pd.read_csv(io.BytesIO(raw),float_precision="round_trip",**kw)
T=readz("b59t.zip","c3092ad00474bad26b346cedbf50673e6b441de39b00858400af1c6026e4032f",["capture_rosters.csv","support_plan.json"])
U=readz("b59u.zip","1717b8f34618181000de7bf61bfa2b47ed42e1fa2806c31d847871f17eca73c0",["empirical_capture_donors.csv","atlas_capture_taxon_support.csv.gz","result.json"])
I=readz("italy.zip","2195700e8c905803e9d1fde72f74beb2b71aeab3eb2c01d555b5a30fcd4b45a7",["conditional_acoustic_rows.csv","result.json"])
D=csv(T["capture_rosters.csv"]);p0=json.loads(T["support_plan.json"])
arms={}
for tag in ["primary","historical_excluded","min10"]:
    q=D[D.arm==tag].reset_index(drop=True).copy()
    cols=["species","panel","landscape","country","low","high","effort_ratio"]
    req(sha(q[cols].to_csv(index=False).encode())==p0[tag]["identity_sha256"],tag+" identity")
    req(len(q)==p0[tag]["rows"] and not q.duplicated(["species","panel"]).any() and (q.n==q.low+q.high).all() and (q.n>0).all() and (q.effort_ratio>0).all(),"count and roster")
    arms[tag]=q
p=arms["primary"];req(len(p)==135 and p.species.nunique()==23 and p.landscape.nunique()==14 and p.panel.nunique()==15 and p.country.nunique()==5 and p.n.sum()==6474,"primary census")
u=csv(U["empirical_capture_donors.csv"])
cols=["species","panel","landscape","country","low","high","n","effort_ratio"]
req(u[cols].sort_values(["species","panel"]).reset_index(drop=True).equals(p[cols].sort_values(["species","panel"]).reset_index(drop=True)),"U donor replay")
hist=set(u[u.historical_label].species)
F=csv(I["conditional_acoustic_rows.csv"]);labels=json.loads(I["result.json"])["support"]["primary_group"]["labels"]
F=F[F.label.isin(labels)].rename(columns={"label":"species","plot":"landscape","ground":"low","canopy":"high","total":"n","y":"p"}).copy()
F["panel"]=F.landscape;F["country"]="Italy";F["effort_ratio"]=1.
req(len(F)==100 and F.species.nunique()==6 and F.landscape.nunique()==19 and not F.duplicated(["species","panel"]).any(),"Italy identity")
arms["Italy"]=F
def roster(d,minland):
    out={}
    for a,b in itertools.combinations(sorted(set(d.species)),2):
        x=d[d.species==a].merge(d[d.species==b],on=["panel","landscape","country"],suffixes=("_a","_b"),validate="one_to_one")
        if x.landscape.nunique()>=minland:out[(a,b)]=x
    return out
pairs={k:roster(v,6 if k=="Italy" else 3) for k,v in arms.items()}
req(len(pairs["primary"])==138,"B59T matched pair roster")
plan={};cases={}
for tag,rr in pairs.items():
    for held_unit in (["landscape","group"] if tag=="Italy" else ["landscape","country"]):
        for mode in (["raw"] if tag=="Italy" else ["raw","nominal"]):
            k="|".join([tag,held_unit,mode]);out=[];targets=sum(len(x) for x in rr.values())
            for (a,b),x in rr.items():
                if held_unit=="group":
                    req("group_a" in x and "group_b" in x and (x.group_a==x.group_b).all(),"Italian signature group")
                    unit="group_a"
                else:unit=held_unit
                for held,te in x.groupby(unit):
                    tr=x[x[unit]!=held].copy()
                    req(not set(tr.landscape)&set(te.landscape),"whole landscape leakage")
                    if tr.landscape.nunique()<(5 if tag=="Italy" else 2):continue
                    for r in te.itertuples(index=False):out.append((a,b,r,tr,held))
            cases[k]=out;plan[k]={"target_rows":targets,"held_rows":len(out),"coverage":len(out)/max(targets,1),"pairs":len({(a,b) for a,b,r,t,h in out}),"taxa":len({s for a,b,r,t,h in out for s in (a,b)}),"landscapes":len({r.landscape for a,b,r,t,h in out}),"countries":len({r.country for a,b,r,t,h in out})}
save(OUT/"support_plan.json",plan);emit("EXT10_SUPPORT",plan)
grid=np.arange(-100,100,dtype=np.int64)
audit={"max_pmf_error":0.,"max_joint_direct_error":0.,"max_moment_error":0.,"direct_cases":0}
def close(k,err,tol=2e-9):
    err=float(err);req(np.isfinite(err) and err<tol,k+" "+str(err));audit[k]=max(audit[k],err)
def forecast(nA,hA,nB,hB,pa,pb,w,direct=False):
    xa=np.arange(nA+1,dtype=np.int64);xb=np.arange(nB+1,dtype=np.int64)
    A=binom.pmf(xa[None,:],nA,pa[:,None]);B=binom.pmf(xb[None,:],nB,pb[:,None])
    close("max_pmf_error",max(abs(A.sum(1)-1).max(),abs(B.sum(1)-1).max()))
    A/=A.sum(1)[:,None];B/=B.sum(1)[:,None]
    am=w@A;bm=w@B
    ma=float(w@pa);mb=float(w@pb)
    close("max_moment_error",max(abs(am@(xa/nA)-ma),abs(bm@(xb/nB)-mb)))
    # For D<=k/100, integer arithmetic gives exact lower bound on H_b.
    num=(100*xa[None,:]-grid[:,None]*nA)*nB;den=100*nA
    j=np.clip(-((-num)//den),0,nB+1)
    def cdf(a,b):
        tail=np.r_[np.cumsum(b[::-1])[::-1],0.]
        return tail[j]@a
    C=sum(wi*cdf(a,b) for wi,a,b in zip(w,A,B));J=cdf(am,bm)
    req(np.all(np.diff(C)>=-1e-10) and np.all(np.diff(J)>=-1e-10) and min(C.min(),J.min())>=-1e-10 and max(C.max(),J.max())<=1+1e-10,"CDF bounds")
    C=np.clip(C,0,1);J=np.clip(J,0,1)
    truth=100*(hA*nB-hB*nA)<=grid*nA*nB
    loga=binom.logpmf(hA,nA,pa);logb=binom.logpmf(hB,nB,pb);lw=np.log(w)
    llC=float(-logsumexp(lw+loga+logb));llI=float(-logsumexp(lw+loga)-logsumexp(lw+logb))
    cov=float(w@((pa-ma)*(pb-mb)))
    va=float(am@((xa/nA-ma)**2));vb=float(bm@((xb/nB-mb)**2))
    vc=va+vb-2*cov;vi=va+vb;req(vc>=-1e-10,"joint variance")
    if direct:
        c=np.einsum("k,ki,kj->ij",w,A,B);ind=np.outer(am,bm)
        d=xa[:,None]/nA-xb[None,:]/nB
        close("max_joint_direct_error",max(abs(c.sum(0)-bm).max(),abs(c.sum(1)-am).max(),abs(c.sum()-1),abs(ind.sum()-1)))
        for jj0,k in enumerate(grid):
            z=100*(xa[:,None]*nB-xb[None,:]*nA)<=k*nA*nB
            close("max_joint_direct_error",max(abs(c[z].sum()-C[jj0]),abs(ind[z].sum()-J[jj0])))
        close("max_moment_error",max(abs((c*(d-(ma-mb))**2).sum()-vc),abs((ind*(d-(ma-mb))**2).sum()-vi)))
        audit["direct_cases"]+=1
    obs=hA/nA-hB/nB;order=bool(hA*nB>hB*nA)
    return {"mean_a":ma,"mean_b":mb,"mean_difference":ma-mb,"observed_difference":obs,"donor_covariance":cov,"C_var_difference":vc,"I_var_difference":vi,"C_expected_squared_difference":vc+(ma-mb)**2,"I_expected_squared_difference":vi+(ma-mb)**2,"C_RPS":float(np.mean((C-truth)**2)),"I_RPS":float(np.mean((J-truth)**2)),"C_log":llC,"I_log":llI,"C_order_prob":float(1-C[100]),"I_order_prob":float(1-J[100]),"C_order_brier":float((1-C[100]-order)**2),"I_order_brier":float((1-J[100]-order)**2)}
forecast(3,1,4,2,np.array([.2,.8]),np.array([.1,.7]),np.array([.4,.6]),True)
forecast(5,4,3,0,np.array([.2,.8]),np.array([.9,.3]),np.array([.5,.5]),True)
pred=[];did=False
for k,folds in cases.items():
    tag,unit,mode=k.split("|")
    for a,b,r,tr,held in folds:
        w=1/(tr.landscape.nunique()*tr.groupby("landscape").panel.transform("size").to_numpy(float));req(abs(w.sum()-1)<1e-12,"donor weights")
        pa=(tr.high_a.to_numpy(float)+.5)/(tr.n_a.to_numpy(float)+1);pb=(tr.high_b.to_numpy(float)+.5)/(tr.n_b.to_numpy(float)+1)
        if mode=="nominal":
            def re(p,target,donor):
                o=p/(1-p)*target/donor;return o/(1+o)
            pa=re(pa,r.effort_ratio_a,tr.effort_ratio_a.to_numpy(float));pb=re(pb,r.effort_ratio_b,tr.effort_ratio_b.to_numpy(float))
        nA,nB,hA,hB=int(r.n_a),int(r.n_b),int(r.high_a),int(r.high_b)
        direct=not did and nA<=30 and nB<=30
        z=forecast(nA,hA,nB,hB,pa,pb,w,direct);did|=direct
        req(abs(z["C_var_difference"]-z["I_var_difference"]+2*z["donor_covariance"])<1e-10,"covariance identity")
        pred.append({"arm":tag,"held_unit":unit,"mode":mode,"species_a":a,"species_b":b,"held":held,"landscape":r.landscape,"country":r.country,"panel":r.panel,"n_a":nA,"n_b":nB,"high_a":hA,"high_b":hB,"donor_landscapes":tr.landscape.nunique(),"donor_panels":"|".join(tr.panel.astype(str)),**z})
    emit("EXT10_PRED_DONE",{"arm":k,"rows":len(folds)})
P=pd.DataFrame(pred);P.to_csv(OUT/"paired_held_predictions.csv.gz",index=False,compression={"method":"gzip","mtime":0})
metrics=["I_RPS","C_RPS","I_log","C_log","I_order_brier","C_order_brier","donor_covariance","I_var_difference","C_var_difference","I_expected_squared_difference","C_expected_squared_difference"]
def summarize(q,su,unit,tag):
    if len(q)==0:return {"status":"SUPPORT_STOP","support":su,"screen_pass":False}
    g=q.groupby(["country","landscape","panel"])[metrics].mean().groupby(level=[0,1]).mean()
    def avg(v):return v.groupby(level=0).mean().mean() if unit=="country" else v.mean()
    m=avg(g);delta=g.I_RPS-g.C_RPS;dg=delta.groupby(level=0).mean()
    omit=[float(avg(delta.drop(ix))) for ix in delta.index] if len(delta)>1 else []
    omitc=[float(avg(delta[delta.index.get_level_values(0)!=c])) for c in dg.index] if len(dg)>1 else []
    gain=float(m.I_RPS-m.C_RPS);lg=float(m.I_log-m.C_log)
    enough=su["landscapes"]>=10 and su["taxa"]>=15 and su["pairs"]>=50 and su["coverage"]>=.5 and (unit!="country" or su["countries"]>=3)
    gate=enough and gain>0 and lg>0 and (delta>0).sum()>=2*len(delta)/3 and bool(omit) and min(omit)>0
    if unit=="country":gate &= (dg>0).sum()>=2*len(dg)/3 and bool(omitc) and min(omitc)>0
    return {"status":"SINGLE_FOREST_DIAGNOSTIC" if tag=="Italy" else "SCORED" if enough else "SUPPORT_STOP_DESCRIPTIVE_ONLY","support":su,"means":m.to_dict(),"RPS_gain":gain,"percent_RPS_gain":100*gain/float(m.I_RPS) if m.I_RPS>1e-14 else None,"joint_log_gain":lg,"positive_landscapes":int((delta>0).sum()),"positive_countries":int((dg>0).sum()),"omit_landscape_range":[min(omit),max(omit)] if omit else None,"omit_country_range":[min(omitc),max(omitc)] if omitc else None,"landscape_gains":{str(k[1]):float(v) for k,v in delta.items()},"country_gains":{str(k):float(v) for k,v in dg.items()},"positive_covariance_rows":int((q.donor_covariance>1e-12).sum()),"negative_covariance_rows":int((q.donor_covariance< -1e-12).sum()),"screen_pass":bool(gate and tag!="Italy")}
result={"stage":"EXT10 shared observation context","arms":{},"audit":audit}
for k,su in plan.items():
    tag,unit,mode=k.split("|");q=P[(P.arm==tag)&(P.held_unit==unit)&(P["mode"]==mode)]
    result["arms"][k]=summarize(q,su,unit,tag)
    emit("EXT10_ARM",{"key":k,**result["arms"][k]})
# Pair source availability only; no predicted vertical FD maps.
A=readz("atlas.zip","61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",["global_native_parent_atlas.csv.gz","release_verification.json"])
req(json.loads(A["release_verification.json"])["status"]=="PASS","atlas verification")
R=readz("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as r:
    names=r["names"];fam=r["family"];gen=r["genus"];tr=r["transform"];shape=tuple(r["shape"]);M=np.unpackbits(r["packed"],axis=1,count=51120).astype(bool);req(shape==(142,360) and int(r["epsg"])==6933,"grid")
req(len(names)==1141 and M.sum()==335117 and M.any(0).sum()==15206,"range census")
G=csv(A["global_native_parent_atlas.csv.gz"],compression="gzip");ids=G.parent_id.to_numpy(int)
req(len(G)==15213 and G.parent_id.is_unique and np.array_equal(ids,G.row.to_numpy(int)*360+G.col.to_numpy(int)),"atlas identity")
M=M[:,ids];n=M.sum(0);req(np.array_equal(n,G.mapped_richness),"mapped richness")
forest=G.forest_H1_quality.eq(1).to_numpy();req(forest.sum()==3774,"forest roster")
zU=csv(U["atlas_capture_taxon_support.csv.gz"],compression="gzip").set_index("parent_id").loc[ids]
spp=set(p.species);idx={s:i for i,s in enumerate(names)};req(spp<=set(names),"exact nominal names")
cnt=M[[idx[s] for s in sorted(spp)]].sum(0);req(np.array_equal(cnt,zU.exact_recurrent_capture_taxa),"U taxon support replay")
T1=readz("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","result.json"])
W=csv(T1["fine_trait_mapping.csv"]).set_index("species").loc[names];req(np.array_equal(W.family,fam) and np.array_equal(W.genus,gen),"taxonomy")
zz=W[["AR","WL_N_m2"]].to_numpy(float);known=np.isfinite(zz).all(1)&(zz>0).all(1);req(known.sum()==264,"wing roster")
v=np.log(zz[known]);sc=json.loads(T1["result.json"])["source"]["scales"]["physical"];req(np.allclose(v.mean(0),sc["mean_log"]) and np.allclose(v.std(0),sc["sd_log"]),"wing scale")
zz[known]=(v-v.mean(0))/v.std(0)
B=M[known].astype(float);nk=B.sum(0)
denpair=n*(n-1)//2;denwing=nk*(nk-1)/2
totaldist=nk*(B.T@(zz[known]**2).sum(1))-((B.T@zz[known])**2).sum(1);req(totaldist.min()>-1e-8,"nonnegative distances");totaldist=np.maximum(totaldist,0)
support=np.zeros(len(G),np.int64);strict=support.copy();wing=support.copy();dist=np.zeros(len(G));pairinfo=[]
for (a,b),q in pairs["primary"].items():
    i,j=idx[a],idx[b];x=M[i]&M[j];support+=x;nonhist=a not in hist and b not in hist
    if nonhist:strict+=x
    w=bool(known[i] and known[j]);d=float(((zz[i]-zz[j])**2).sum()) if w else None
    if w:wing+=x;dist+=x*d
    pairinfo.append({"species_a":a,"species_b":b,"shared_landscapes":q.landscape.nunique(),"shared_panels":len(q),"nonhistorical":nonhist,"measured_wings_both":w,"mapped_cells":int(x.sum()),"wing_distance_sq":d})
req((strict<=support).all() and (support<=denpair).all() and (wing<=denwing).all() and (dist<=totaldist+1e-8).all(),"coverage subset")
for k in np.linspace(0,len(G)-1,50,dtype=int):
    a=zz[known][M[known,k]];direct=float(((a[:,None,:]-a[None,:,:])**2).sum()/2)
    close("max_moment_error",abs(direct-totaldist[k]),1e-8)
def frac(x,y):return np.divide(x,y,out=np.full(len(x),np.nan),where=y>1e-12)
Q=G[["parent_id","row","col","lon","lat","mapped_richness","forest_H1_quality"]].copy()
for k,vv in {"all_mapped_pairs":denpair,"supported_pairs":support,"nonhistorical_supported_pairs":strict,"supported_pair_fraction":frac(support,denpair),"nonhistorical_pair_fraction":frac(strict,denpair),"all_measured_wing_pairs":denwing,"supported_measured_wing_pairs":wing,"supported_wing_pair_fraction":frac(wing,denwing),"total_measured_wing_distance":totaldist,"supported_wing_distance":dist,"supported_wing_distance_fraction":frac(dist,totaldist)}.items():Q[k]=vv
def cohort(name,pin,ppin,csvpin,expected):
    s=readz(name,pin,["plan.json","parents.csv","source_summary.json"]);req(sha(s["plan.json"])==ppin,"old plan");rec=json.loads(s["source_summary.json"])
    req(sha(s["parents.csv"])==csvpin==rec["parent_csv_sha256"],"old parents")
    d=csv(s["parents.csv"]);pl=json.loads(s["plan.json"]);req(len(d)==expected and d.parent_id.is_unique,"complete cohort")
    return set(x["parent_id"] for x in pl["parents"]),set(d.parent_id)
p8,c8=cohort("ext8.zip","ac004a0da349bab7554aa719a6aca5919f50c21697894618cc531cf0ac3dfcce","0a4fac21a77f48fd32735557e8b1624756126c8effe47afa5bb4fd4a4b09d579","922c3524f1ddd4779998446a05eb1bce3fd81378d988de91d51d0b5f63e95171",177)
p9,c9=cohort("ext9.zip","31e950feb1da91ad01c314388eb781493f54a23d27b2d5b4045120bfc8eac658","b28debef1c6eec22f3c06dceaa02ac70c1305e4d248c12bb620fbca3eafc0f7c","4f75058ab5d8efd46b28e4b7d0f7a203b475ea2ceb76b9b269023cbb92799b50",149)
req(not p8&p9 and c8<=p8 and c9<=p9 and (p8|p9)<=set(ids[forest]),"cohort identity")
for k,s in [("EXT8_selected",p8),("EXT9_selected",p9),("EXT8_complete",c8),("EXT9_complete",c9)]:Q[k]=Q.parent_id.isin(s)
def coverage(mask):
    q=Q[mask];o={"cells":len(q),"positive_pair_cells":int((q.all_mapped_pairs>0).sum()),"cells_with_supported_pairs":int((q.supported_pairs>0).sum()),"cells_with_supported_wing_distance":int((q.supported_wing_distance>0).sum())}
    for label,num,den,fc in [("all_pairs","supported_pairs","all_mapped_pairs","supported_pair_fraction"),("nonhistorical_pairs","nonhistorical_supported_pairs","all_mapped_pairs","nonhistorical_pair_fraction"),("measured_wing_pairs","supported_measured_wing_pairs","all_measured_wing_pairs","supported_wing_pair_fraction"),("measured_wing_distance","supported_wing_distance","total_measured_wing_distance","supported_wing_distance_fraction")]:
        a=float(q[num].sum());b=float(q[den].sum());v=q[fc].dropna()
        o[label]={"numerator":a,"denominator":b,"ratio_of_sums":a/b if b>1e-12 else None,"equal_cell_mean":float(v.mean()) if len(v) else None,"eligible_cells":len(v)}
    return o
cover={"global":coverage(n>0),"forest":coverage(forest)}
for k in ["EXT8_selected","EXT9_selected","EXT8_complete","EXT9_complete"]:cover[k]=coverage(Q[k])
Q.to_csv(OUT/"macro_pair_support.csv.gz",index=False,compression={"method":"gzip","mtime":0});pd.DataFrame(pairinfo).to_csv(OUT/"pair_catalogue.csv",index=False)
bands=["supported_pairs","nonhistorical_supported_pairs","supported_pair_fraction","supported_wing_distance_fraction"]
ras=np.full((4,51120),-9999.,np.float32)
for j,k in enumerate(bands):
    v=Q[k].to_numpy(float);ok=np.isfinite(v);ras[j,ids[ok]]=v[ok]
ras=ras.reshape((4,)+shape);f=OUT/"macro_pair_support.tif"
with rasterio.open(f,"w",driver="GTiff",width=360,height=142,count=4,dtype="float32",crs="EPSG:6933",transform=Affine(*tr),nodata=-9999.,compress="deflate") as r:
    r.write(ras);r.update_tags(scope="Mapped pair source availability, not joint occupancy or calibrated vertical FD")
    for j,k in enumerate(bands,1):r.set_band_description(j,k)
with rasterio.open(f) as r:req(np.array_equal(r.read(),ras) and r.descriptions==tuple(bands) and r.crs.to_epsg()==6933,"raster readback")
result["macro_pair_support"]={"pairs":len(pairinfo),"nonhistorical_pairs":sum(v["nonhistorical"] for v in pairinfo),"measured_wing_pairs":sum(v["measured_wings_both"] for v in pairinfo),"coverage":cover,"raster_sha256":sha(f.read_bytes())}
result["height_calibrated"]=False
save(OUT/"result.json",result);emit("EXT10_ATLAS",result["macro_pair_support"]);emit("EXT10_AUDIT",audit);print("EXT10_DONE",flush=True)
