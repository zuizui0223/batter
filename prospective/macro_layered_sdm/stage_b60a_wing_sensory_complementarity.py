"""B60A: matched mapped wing and sensory disparity, conditional on family and coarse ecology.
No altitude inference or observed coexistence claim.
"""
import hashlib,io,json,zipfile,sys,itertools,collections,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
import rasterio
from affine import Affine
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
N=1999;SEED=20261206;receipts={};audit={}
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def emit(k,x):print(k,json.dumps(x,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
def load(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" SHA256")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");o={}
        for n in ns:
            a=[x for x in z.namelist() if x.endswith(n)];req(len(a)==1,n+" unique");o[n]=z.read(a[0])
    receipts[f]={"archive_sha256":pin,"members":{k:sha(v) for k,v in o.items()}};return o
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
def close(k,a,b,tol=1e-9):
    a,b=np.asarray(a,float),np.asarray(b,float);req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),k+" shape")
    ok=~np.isnan(a);req(np.isfinite(a[ok]).all() and np.isfinite(b[ok]).all(),k+" finite")
    e=float(np.max(abs(a[ok]-b[ok]),initial=0));req(e<tol,k+" "+str(e));audit[k]=max(audit.get(k,0.),e)
def ratio(a,b):return float(a/b) if b>1e-14 else None
T=load("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","sensory_source_rows.csv","result.json","physical_sensory_atlas.csv.gz"])
S=load("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a",["strategy_source_mapping.json"])
R=load("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
V=load("atlas.zip","61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",["global_native_parent_atlas.csv.gz","release_verification.json"])
req(json.loads(V["release_verification.json"])["status"]=="PASS","verified original atlas")
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as z:
    names0=z["names"];fam0=z["family"];gen0=z["genus"];tr=z["transform"];shape=tuple(z["shape"])
    req(shape==(142,360) and int(z["epsg"])==6933,"grid")
    M0=np.unpackbits(z["packed"],axis=1,count=51120).astype(bool)
req(len(names0)==1141 and len(set(names0))==1141 and M0.sum()==335117 and M0.any(0).sum()==15206,"range census")
T0=csv(T["fine_trait_mapping.csv"]).set_index("species").loc[names0]
req(np.array_equal(T0.family,fam0) and np.array_equal(T0.genus,gen0),"exact source taxonomy")
sc=json.loads(T["result.json"])["source"]["scales"]
def standardize(cols,tag,n):
    x=T0[cols].to_numpy(float);ok=np.isfinite(x).all(1)&(x>0).all(1);req(ok.sum()==n,tag+" roster")
    z=np.full_like(x,np.nan);v=np.log(x[ok]);close(tag+" source mean",v.mean(0),sc[tag]["mean_log"]);close(tag+" source SD",v.std(0),sc[tag]["sd_log"])
    z[ok]=(v-v.mean(0))/v.std(0);return z,ok
W0,wm=standardize(["AR","WL_N_m2"],"physical",264);A0,am=standardize(["EO","CD"],"sensory",105)
req((wm&am).sum()==68,"B58Y physical sensory overlap")
strategy={};lookup={k:i for i,k in enumerate(names0)}
for a in json.loads(S["strategy_source_mapping.json"]):
    n=a["species"];i=lookup[n];req(n not in strategy and a["family"]==fam0[i] and a["genus"]==gen0[i],"exact strategy taxonomy")
    v=np.array(a["diet"],float);req(a["stratum"] in ["A","Ar","G","S"] and (v>=0).all() and abs(v.sum()-1)<1e-10,"strategy profile")
    strategy[n]=a
req(len(strategy)==1035 and np.array_equal(T0.coarse.to_numpy(bool),np.isin(names0,list(strategy))),"strategy roster")
ix=np.flatnonzero(wm&am&np.isin(names0,list(strategy)))
names=names0[ix];fam=fam0[ix];gen=gen0[ix];W=W0[ix];A=A0[ix]
prof=[(strategy[n]["stratum"],*tuple(np.round(strategy[n]["diet"],12))) for n in names]
for i,n in enumerate(names):
    close("literal rounded diet",np.array(prof[i][1:]),strategy[n]["diet"])
for i,j in itertools.combinations(range(len(names)),2):
    eq=strategy[names[i]]["stratum"]==strategy[names[j]]["stratum"] and np.max(abs(np.array(strategy[names[i]]["diet"])-np.array(strategy[names[j]]["diet"])))<=1e-12
    req(eq==(prof[i]==prof[j]),"profile tolerance identity")
exact=np.array([strategy[n]["exact_iucn"] for n in names],bool);nos=np.array([strategy[n]["no_split"] for n in names],bool)
sr=csv(T["sensory_source_rows.csv"],keep_default_na=False).set_index("species")
req(sr.index.is_unique and set(names)<=set(sr.index),"source reference")
refs=np.array([str(sr.loc[n,"references"]).strip() for n in names])
req(all(refs),"acoustic references")
close("acoustic raw replay",T0.loc[names,["EO","CD"]],sr.loc[names,["EO","CD"]])
D=csv(V["global_native_parent_atlas.csv.gz"],compression="gzip").sort_values("parent_id").reset_index(drop=True)
ids=D.parent_id.to_numpy(int);req(len(D)==15213 and D.parent_id.is_unique and np.array_equal(ids,D.row*360+D.col),"atlas keys")
M=M0[ix][:,ids].T.astype(float);base=M0[:,ids].sum(0);close("original mapped richness",base,D.mapped_richness)
# Fixed full-source pair distances and taxonomy.
L=len(names);ii,jj=np.triu_indices(L,1)
WX=np.stack([cdist(W[:,[k]],W[:,[k]],"sqeuclidean")[ii,jj] for k in range(2)])
AX=np.stack([cdist(A[:,[k]],A[:,[k]],"sqeuclidean")[ii,jj] for k in range(2)])
x=WX.sum(0);y=AX.sum(0);same=np.array([prof[i]==prof[j] for i,j in zip(ii,jj)])
cl=np.where(fam[ii]!=fam[jj],"BF",np.where(gen[ii]!=gen[jj],"BG","WG"))
block_names=[(str(fam[i]),prof[i]) for i in range(L)];block_vocab=sorted(set(block_names));blocks=np.array([block_vocab.index(k) for k in block_names])
pairblock=[tuple(sorted((int(blocks[i]),int(blocks[j])))) for i,j in zip(ii,jj)]
pv=sorted(set(pairblock));gix=np.array([pv.index(k) for k in pairblock])
fkeys=[tuple(sorted((str(fam[i]),str(fam[j])))) for i,j in zip(ii,jj)];fv=sorted(set(fkeys));fix=np.array([fv.index(k) for k in fkeys])
thresholds={};near=np.zeros(len(ii),bool);high=np.zeros(len(ii),bool)
for c in ["BF","BG","WG"]:
    m=same&(cl==c)
    if not m.any():thresholds[c]={"pairs":0};continue
    a,b=np.quantile(x[m],.25),np.quantile(y[m],.75)
    near[m]=x[m]<=a;high[m]=y[m]>=b
    thresholds[c]={"pairs":int(m.sum()),"wing_q25":float(a),"acoustic_q75":float(b),"wing_ties":int((x[m]==a).sum()),"acoustic_ties":int((y[m]==b).sum()),"wing_near_pairs":int(near[m].sum()),"acoustic_high_pairs":int(high[m].sum()),"variable":bool(np.ptp(x[m])>1e-12 and np.ptp(y[m])>1e-12)}
    if not thresholds[c]["variable"]:near[m]=False;high[m]=False
source={"wing_known":int(wm.sum()),"sound_known":int(am.sum()),"wing_sound_intersection":int((wm&am).sum()),"strategy_joint":L,"same_coarse_source_pairs":int(same.sum()),"family_profile_blocks":len(block_vocab),"references":len(set(refs)),"thresholds":thresholds}
emit("B60A_SOURCE",source)
regions=["Africa","Australasia","East_Asia","Europe","North_America","South_America"]
def weights(d,equal=False):
    w=np.zeros(len(d));d=d.reset_index(drop=True)
    for g,a in d.groupby("region"):
        k=a.row.to_numpy(int)//8*1000+a.col.to_numpy(int)//8
        _,iv,n=np.unique(k,return_inverse=True,return_counts=True)
        w[a.index]=1/(d.region.nunique()*len(a)) if equal else 1/(d.region.nunique()*len(n)*n[iv])
    close("geographic weights",[w.sum()],[1.]);return w
def setup(mask,minn,cv,forest=False,primary_keys=None,equal=False):
    C=M*mask[None,:];n=C.sum(1);cover=np.divide(n,base,out=np.zeros(len(n)),where=base>0)
    keep=(base>0)&(n>=minn)&(cover>=cv)&D.range_window.isin(regions).to_numpy()
    if forest:keep &= D.forest_H1_quality.eq(1).to_numpy()&D.parent_id.isin(primary_keys).to_numpy()
    info={}
    for g in regions:
        m=keep&D.range_window.eq(g).to_numpy();q=D[m];nb=len(set(zip(q.row//8,q.col//8)));ok=(len(q)>0 if forest else len(q)>=100 and nb>=10)
        info[g]={"candidate_cells":len(q),"blocks":nb,"admitted":bool(ok)}
        if not ok:keep[m]=False
    u=np.flatnonzero(keep);d=D.iloc[u][["parent_id","row","col","range_window","forest_H1_quality"]].rename(columns={"range_window":"region"}).reset_index(drop=True)
    if len(u)==0:return {"cells":0,"support":info}
    P=C[u]/n[u,None];w=weights(d,equal)
    return {"cells":len(d),"data":d,"P":P,"n":n[u],"cover":cover[u],"w":w,"active":P.any(0),"support":info}
arms={}
arms["primary"]=setup(np.ones(L,bool),5,.25)
p=arms["primary"];old=csv(T["physical_sensory_atlas.csv.gz"],compression="gzip")
req(p["cells"]==len(old)==2134 and p["active"].sum()==42 and set(p["data"].region)=={"Africa","Europe","North_America"},"B57 primary exact census")
old["parent_id"]=old.row*360+old.col;old=old.set_index("parent_id").loc[p["data"].parent_id]
req(np.array_equal(old.region.to_numpy(),p["data"].region),"B57 region keys")
close("B57 matched richness",p["n"],old.matched_n);close("B57 matched coverage",p["cover"],old.coverage)
for k,zz in [("physical",W),("sensory",A)]:
    pp=p["P"];Q=2*(pp@(zz*zz).sum(1)-(pp@zz* (pp@zz)).sum(1))
    close("B57 "+k+" Q",Q/2,old[k+"_Q"])
for tag,mm,kn,cv,forest,eq in [("min3_no_coverage",np.ones(L,bool),3,0,False,False),("min5_no_coverage",np.ones(L,bool),5,0,False,False),("coverage50",np.ones(L,bool),5,.5,False,False),("exact_iucn",exact,5,.25,False,False),("no_split",nos,5,.25,False,False),("forest_primary_intersection",np.ones(L,bool),5,.25,True,False),("equal_region_cell",np.ones(L,bool),5,.25,False,True)]:
    arms[tag]=setup(mm,kn,cv,forest,p["data"].parent_id,eq)
plan={}
for k,z in arms.items():
    q={"cells":z["cells"],"support":z["support"]}
    if z["cells"]:
        q.update(active_taxa=int(z["active"].sum()),regions=sorted(set(z["data"].region)),weighted_coverage=float(z["w"]@z["cover"]),
                 identity_sha256=sha(z["data"][["parent_id","region"]].to_csv(index=False).encode()))
    plan[k]=q
save(OUT/"support_plan.json",plan);emit("B60A_SUPPORT",plan)
# Conditional covariance, exact within-stratum weighted centering.
def assoc(g,mask,xx,yy,group):
    q=g*mask;total=q.sum();sel=q>1e-16
    if total<=1e-14:return {"status":"SUPPORT_STOP","pair_mass":0.},np.zeros(len(g))
    x0=np.zeros(len(g));y0=np.zeros(len(g));nvar=0;stats=[]
    for k in np.unique(group[sel]):
        m=sel&(group==k);w=q[m];a=xx[m];b=yy[m];mu=w@a/w.sum();mv=w@b/w.sum()
        x0[m]=a-mu;y0[m]=b-mv
        close("centered x",[w@x0[m]],[0.])
        close("centered y",[w@y0[m]],[0.])
        if w@(x0[m]**2)>1e-12 and w@(y0[m]**2)>1e-12:nvar+=1
        stats.append({"stratum":int(k),"pairs":int(m.sum()),"mass":float(w.sum()),"Wmean":float(mu),"Amean":float(mv),
                      "covariance_contribution":float(w@(x0[m]*y0[m])/total)})
    coef=q*x0/total;v=float(coef@yy);v2=float((q/total)@(x0*y0))
    close("conditional covariance",[v],[v2]);vx=float((q/total)@(x0*x0));vy=float((q/total)@(y0*y0))
    out={"status":"DESCRIPTIVE","pair_mass":float(total),"pairs":int(sel.sum()),"species":len(set(ii[sel])|set(jj[sel])),"groups":len(stats),"nondegenerate_groups":nvar,
         "covariance":v,"var_W":vx,"var_A":vy,"r":ratio(v,math.sqrt(vx*vy)),"nonzero_coefficients":int((abs(coef)>1e-14).sum()),"strata":stats}
    return out,coef
def hidden(g,mask):
    q=g*mask;den=float(q.sum());qa=float(q@y)
    return {"pairs":int((q>1e-16).sum()),"pair_mass":den,"acoustic_Q":qa,"wing_Q":float(q@x),
      "wing_near_pairs":int(((q>1e-16)&near).sum()),"near_mass_fraction":ratio(float(q@near),den),
      "near_acoustic_Q_fraction":ratio(float(q@(y*near)),qa),
      "near_vs_all_mean_acoustic_distance":ratio(float(q@(y*near))/float(q@near),qa/den) if den>1e-14 and q@near>1e-14 and qa>1e-14 else None,
      "near_and_acoustic_high_mass_fraction_of_near":ratio(float(q@(near&high)),float(q@near))}
def overview(g):
    a,coef=assoc(g,same,x,y,gix);raw,_=assoc(g,same,x,y,np.zeros(len(g),int));f,_=assoc(g,np.ones(len(g),bool),x,y,fix)
    return {"all_pairs":int((g>1e-16).sum()),"all_pair_mass":float(g.sum()),"all_wing_Q":float(g@x),"all_acoustic_Q":float(g@y),
       "same_code_mass_fraction":ratio(float(g@same),float(g.sum())),"same_code_sound_Q_fraction":ratio(float(g@(y*same)),float(g@y)),
       "conditional":a,"same_code_unconditioned":raw["r"] if "r" in raw else None,"all_family_pair_conditioned":f["r"] if "r" in f else None,
       "hidden":hidden(g,same),"taxonomic":{k:hidden(g,same&(cl==k)) for k in ["BF","BG","WG"]},
       "within_family":assoc(g,same&(cl!="BF"),x,y,gix)[0],"between_family":assoc(g,same&(cl=="BF"),x,y,gix)[0],
       "marginal_axes":{k:assoc(g,same,xx,yy,gix)[0].get("r") for k,xx,yy in [("EO",x,AX[0]),("CD",x,AX[1]),("AR",WX[0],y),("WL",WX[1],y)]}},coef
def pairmass(P,w):
    G=P.T@(w[:,None]*P);g=2*G[ii,jj]
    close("distinct mass",[g.sum()],[w@(1-(P*P).sum(1))])
    for k,z in [(x,W),(y,A)]:
        q=2*(P@(z*z).sum(1)-((P@z)**2).sum(1));close("weighted direct Rao",[g@k],[w@q])
    return g
def permutation(g,coef,info,active,byref=False):
    lab=[(int(blocks[i]),refs[i]) if byref else (int(blocks[i]),) for i in range(L)]
    gs=[np.flatnonzero(active&np.array([k==h for k in lab])) for h in sorted(set(lab))]
    gs=[j for j in gs if len(j)]
    e=np.zeros(len(g));ad=cdist(A,A,"sqeuclidean")
    label=np.full(L,-1,int)
    for i,j in enumerate(gs):label[j]=i
    for i,j in itertools.combinations_with_replacement(range(len(gs)),2):
        a,b=gs[i],gs[j];m=((label[ii]==i)&(label[jj]==j))|((label[ii]==j)&(label[jj]==i))
        q=ad[np.ix_(a,b)]
        e[m]=q.sum()/(len(a)*(len(a)-1)) if i==j and len(a)>1 else q.mean() if i!=j else 0.
    ex=float(coef@e)
    if not byref:close("analytic null zero",[ex],[0.])
    involved=np.zeros(L,bool);nz=abs(coef)>1e-14;involved[ii[nz]]=True;involved[jj[nz]]=True
    movable=[j for j in gs if len(j)>1 and len(set(map(tuple,A[j])))>1 and involved[j].any()]
    support={"movable_blocks":len(movable),"movable_taxa":sum(map(len,movable)),"nonzero_coefficients":int(nz.sum()),"nondegenerate_groups":info.get("nondegenerate_groups",0),
             "exact_expected_covariance":ex,"conditional_on_reference_string":byref}
    supported=len(movable)>=4 and support["movable_taxa"]>=20 and nz.sum()>=30 and support["nondegenerate_groups"]>=5
    out={**support,"status":"SUPPORT_STOP","p_two_sided":None}
    if not supported:return out
    rng=np.random.default_rng([SEED,int(byref)]);p=np.tile(np.arange(L),(N,1))
    # Permute all movable active blocks in a single shared global assignment per draw.
    for j in gs:
        if len(j)>1:p[:,j]=np.stack([rng.permutation(j) for _ in range(N)])
    dr=ad[p[:,ii],p[:,jj]]@coef;obs=float(coef@y)
    sd=float(dr.std());distinct=len(np.unique(dr.round(12)));ok=sd>1e-12 and distinct>=20
    out.update(status="COMPUTED" if ok else "SUPPORT_STOP",observed=obs,null_mean=float(dr.mean()),null_sd=sd,distinct_statistics=distinct,
       null_interval=np.quantile(dr,[.025,.975]).tolist(),draws=N,p_two_sided=float((1+np.sum(abs(dr-ex)>=abs(obs-ex)-1e-12))/(N+1)) if ok else None)
    pd.DataFrame({"covariance":dr}).to_csv(OUT/("reference_restricted_null.csv" if byref else "primary_null.csv"),index=False)
    return out
# New pair-level geography, exact same roster across both trait spaces.
result={"stage":"B60A matched pair complementarity","height_calibrated":False,"source":source,"source_receipts":receipts,"support":plan,"arms":{}}
pairs=[];cells=[];maincell=None
for k,z in arms.items():
    if not z["cells"]:result["arms"][k]={"status":"SUPPORT_STOP"};continue
    P=z["P"];w=z["w"];d=z["data"];g=pairmass(P,w);q,coef=overview(g)
    q["status"]="DESCRIPTIVE";q["regional"]={}
    if k=="primary":
        q["null"]=permutation(g,coef,q["conditional"],z["active"])
        q["reference_null"]=permutation(g,coef,q["conditional"],z["active"],True)
    for r in sorted(set(d.region)):
        m=d.region.eq(r).to_numpy();gg=pairmass(P[m],w[m]/w[m].sum());o,_=overview(gg);q["regional"][r]=o
        if k=="primary":
            for h in np.flatnonzero(gg>1e-16):
                pairs.append({"scope":r,"species_a":str(names[ii[h]]),"species_b":str(names[jj[h]]),"family_a":str(fam[ii[h]]),"family_b":str(fam[jj[h]]),
                    "genus_a":str(gen[ii[h]]),"genus_b":str(gen[jj[h]]),"class":cl[h],"same_coarse":bool(same[h]),"pair_stratum":int(gix[h]),"pair_mass":float(gg[h]),"wing_distance":float(x[h]),"sound_distance":float(y[h]),"near":bool(near[h]),"acoustic_high":bool(high[h])})
    if k=="primary":
        for h in np.flatnonzero(g>1e-16):
            pairs.append({"scope":"all","species_a":str(names[ii[h]]),"species_b":str(names[jj[h]]),"family_a":str(fam[ii[h]]),"family_b":str(fam[jj[h]]),"genus_a":str(gen[ii[h]]),"genus_b":str(gen[jj[h]]),"class":cl[h],"same_coarse":bool(same[h]),"pair_stratum":int(gix[h]),"pair_mass":float(g[h]),"wing_distance":float(x[h]),"sound_distance":float(y[h]),"near":bool(near[h]),"acoustic_high":bool(high[h])})
        # Independent leave-one-region descriptive association (no new p).
        q["omit_region"]={}
        for r in sorted(set(d.region)):
            m=~d.region.eq(r).to_numpy();gg=pairmass(P[m],w[m]/w[m].sum());q["omit_region"][r]=assoc(gg,same,x,y,gix)[0].get("r")
        # Exact per-cell pair quantities, independently audit 40 cells.
        def matrix(v):
            b=np.zeros((L,L));b[ii,jj]=v;b[jj,ii]=v;return b
        a=d.copy();a["matched_taxa"]=z["n"].astype(int);a["matched_fraction"]=z["cover"];a["weight"]=w
        for key,vec in [("wing_Q",x),("sensory_Q",y),("same_code_pair_mass",same.astype(float)),("same_code_sensory_Q",y*same),("wing_near_pair_mass",near.astype(float)),("wing_near_sensory_Q",y*near),("wing_near_acoustic_high_mass",(near&high).astype(float))]:
            a[key]=((P@matrix(vec))*P).sum(1)
        for h in np.linspace(0,len(P)-1,40,dtype=int):
            j=np.flatnonzero(P[h]);v=np.array([0.,0.,0.])
            for i,t in itertools.combinations(j,2):
                k0=np.flatnonzero((ii==i)&(jj==t))[0];v+=2/len(j)**2*np.array([x[k0],y[k0],y[k0]*near[k0]])
            close("direct cell pair replay",a.loc[h,["wing_Q","sensory_Q","wing_near_sensory_Q"]].to_numpy(float),v)
        close("cell sum acoustic Q",[w@a.sensory_Q],[g@y]);close("cell sum hidden Q",[w@a.wing_near_sensory_Q],[g@(y*near)])
        a["near_sound_Q_fraction"]=np.divide(a.wing_near_sensory_Q,a.same_code_sensory_Q,out=np.full(len(a),np.nan),where=a.same_code_sensory_Q>1e-14)
        maincell=a
    result["arms"][k]=q
    def compact(a):return {"conditional_r":a["conditional"].get("r"),"pair_groups":a["conditional"].get("nondegenerate_groups"),"same_code_mass_fraction":a["same_code_mass_fraction"],"same_code_sound_Q_fraction":a["same_code_sound_Q_fraction"],"hidden":a["hidden"],"taxonomic":a["taxonomic"],"marginal_axes":a["marginal_axes"]}
    emit("B60A_ARM",{"arm":k,**compact(q),"regional":{r:compact(v) for r,v in q["regional"].items()},"null":q.get("null"),"reference_null":q.get("reference_null"),"omit_region":q.get("omit_region")})
req(maincell is not None,"primary cells")
pd.DataFrame(pairs).to_csv(OUT/"primary_mapped_pairs.csv.gz",index=False,compression={"method":"gzip","mtime":0})
maincell.to_csv(OUT/"primary_cell_joint_FD.csv.gz",index=False,compression={"method":"gzip","mtime":0})
catalogue=pd.DataFrame({"species":names,"family":fam,"genus":gen,"coarse_profile":[json.dumps(p) for p in prof],"AR_z":W[:,0],"WL_z":W[:,1],"EO_z":A[:,0],"CD_z":A[:,1],"acoustic_references":refs,"exact_iucn":exact,"no_split":nos,"active_primary":p["active"] if False else arms["primary"]["active"]})
catalogue.to_csv(OUT/"joint_trait_source_catalogue.csv",index=False)
n=M.sum(1);coverage=np.divide(n,base,out=np.full(len(n),np.nan),where=base>0)
d=D[["parent_id","row","col","range_window","mapped_richness","forest_H1_quality"]].copy();d["matched_taxa"]=n.astype(int);d["matched_fraction"]=coverage
d["primary"]=d.parent_id.isin(maincell.parent_id)
d.to_csv(OUT/"all_native_support.csv.gz",index=False,compression={"method":"gzip","mtime":0})
bcols=["matched_taxa","matched_fraction","wing_Q","sensory_Q","same_code_pair_mass","same_code_sensory_Q","wing_near_pair_mass","wing_near_sensory_Q","near_sound_Q_fraction"]
grid=np.full((len(bcols),51120),-9999.,np.float32)
for j,k in enumerate(bcols):
    q=d if j<2 else maincell;v=q[k].to_numpy(float);ok=np.isfinite(v);grid[j,q.parent_id.to_numpy(int)[ok]]=v[ok].astype(np.float32)
grid=grid.reshape((len(bcols),)+shape);f=OUT/"matched_joint_trait_FD.tif"
with rasterio.open(f,"w",driver="GTiff",width=360,height=142,count=len(bcols),dtype="float32",crs="EPSG:6933",transform=Affine(*tr),nodata=-9999.,compress="deflate") as dst:
    dst.write(grid);dst.update_tags(scope="Measured joint trait roster potential mapped assemblages; no local coexistence, resource overlap or height inference")
    for j,k in enumerate(bcols,1):dst.set_band_description(j,k)
with rasterio.open(f) as src:req(np.array_equal(src.read(),grid) and src.descriptions==tuple(bcols) and src.crs.to_epsg()==6933,"raster readback")
result["raster"]={"sha256":sha(f.read_bytes()),"bands":bcols,"finite_pixels":(grid!=-9999).sum((1,2)).tolist()}
result["audit"]=audit
result["limits"]="Potential mapped assemblages of complete measured trait subset only. Literal coarse profile equality not resource niche equivalence; compiled sound measures heterogeneous, family not branch length. No measured height or causal inference."
save(OUT/"result.json",result);emit("B60A_AUDIT",{"numerical":audit,"raster":result["raster"]});print("B60A_DONE",flush=True)
