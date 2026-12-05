"""FD35: native MDD two-sided mapped replacement and measured PAVD contrast."""
import io,json,hashlib,zipfile,pathlib,sys
import numpy as np,pandas as pd
from scipy.special import xlogy
from scipy.ndimage import binary_dilation
I=pathlib.Path(sys.argv[1]);phase=int(sys.argv[2]);assert phase in [0,1];O=pathlib.Path("fd35b_out");O.mkdir(exist_ok=True)
PINS={
"membership.zip":("7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7","macro_fd_v51b_membership.npz","8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e"),
"availability.zip":("d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1","macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"),
"v83.zip":("843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf"),
"v95b.zip":("c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"),
"wing.zip":("fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"),
"acoustic.zip":("81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4","candidate_table.csv","69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74"),
"elton.zip":("808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd","MamFuncDat.txt",None)}
checks=0;err=0.
def req(x,msg):
 global checks
 assert np.all(x),msg
 checks+=np.asarray(x).size
def close(a,b,tol=1e-9):
 global err
 a,b=np.asarray(a),np.asarray(b);req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),"shape/missing")
 good=np.isfinite(a)&np.isfinite(b);v=float(np.max(abs(a[good]-b[good]))) if good.any() else 0.
 req(v<=tol,("numeric discrepancy",v));err=max(err,v)
def sha(b):return hashlib.sha256(b).hexdigest()
def load(n,extra=None):
 d,m,h=PINS[n];p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==d,"zip "+n)
 with zipfile.ZipFile(p) as z:
  req(z.testzip() is None,"CRC "+n);hits=[v for v in z.namelist() if v==m or v.endswith("/"+m)];req(len(hits)==1,"member "+m);b=z.read(hits[0]);req(h is None or sha(b)==h,"member hash")
  if extra:return b,z.read(extra)
 return b
def arr(b,keys=None):
 with np.load(io.BytesIO(b),allow_pickle=False) as a:return {k:a[k] for k in (keys or a.files)}
b,bb=load("membership.zip","macro_fd_v51b_support_result.json")
req(sha(bb)=="c7f22c05567890f6a406355b19eff2beaa8f7a1503b95749d76bc7db075d536b","membership receipt")
M=arr(b);prior=json.loads(bb);A=arr(load("availability.zip"));V=arr(load("v83.zip"),["row","col","region","regions","values"]);E=arr(load("v95b.zip"),["row","col","region","regions","mean_PAVD","complete","integrated_density_index","foliage_center_m","transform","epsg"])
names=M["names"].astype(str);req(len(names)==160 and len(set(names))==160,"MDD names")
row=A["row"].astype(int);col=A["col"].astype(int);reg=A["regions"][A["region"]].astype(str)
req(len(row)==167361 and int(A["epsg"])==int(E["epsg"])==6933 and np.array_equal(A["shape"],[965,2881]),"grid")
req(sha(np.c_[row,col,A["region"]].astype("<i4").tobytes())==str(M["grid_sha256"])=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","grid SHA")
for k in ["row","col","region","regions"]:
 req(np.array_equal(A[k],V[k]) and np.array_equal(A[k],E[k]),"environment join "+k)
req(np.array_equal(A["transform"],E["transform"]),"transform")
req(E["complete"].all(),"all profiles complete")
for guard in ["guard24","guard12"]:
 q=M[guard];req(q.shape==(160,167361) and set(np.unique(q))=={-1,0,1},"states")
 for ri,rg in enumerate(A["regions"]):
  z=q[:,A["region"]==ri]
  for j,s in enumerate(names):
   expected=prior["geometry_audit"][s]["cell_membership_counts"][guard[-2:]][str(rg)]
   req({k:int((z[j]==v).sum()) for k,v in [("inside",1),("outside",-1),("ambiguous",0)]}==expected,"membership census")
norm=lambda s:s.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
t=pd.read_csv(io.BytesIO(load("wing.zip")));t["species"]=norm(t["scientificName.iucn"]);t=t.set_index("species")
a=pd.read_csv(io.BytesIO(load("acoustic.zip")));a["species"]=norm(a.Species);a=a.set_index("species")
el=pd.read_csv(io.BytesIO(load("elton.zip")),sep="\t",encoding="latin1");el=el[el.Scientific.notna()].copy();el["species"]=norm(el.Scientific);el=el.set_index("species")
req(len(t)==280 and len(a)==329 and len(el)==5400 and t.index.is_unique and a.index.is_unique and el.index.is_unique,"trait source counts")
F=np.log(t[["AR","WL_N_m2","mass_g_physical"]]);S=np.log(a[["PF","Band","Call  Dur"]]);req(np.isfinite(F).all().all() and np.isfinite(S).all().all(),"positive traits")
F=(F-F.mean())/F.std(ddof=0);S=(S-S.mean())/S.std(ddof=0)
dc=["Diet-"+s for s in ["Inv","Vend","Vect","Vfish","Vunk","Scav","Fruit","Nect","Seed","PlantO"]]
ev=el[dc].apply(pd.to_numeric,errors="coerce");ok=ev.notna().all(1)&ev.ge(0).all(1)&ev.le(100).all(1)&ev.sum(1).eq(100)&el["Diet-Certainty"].eq("ABC")
T=np.sqrt(ev[ok]/100)
traits={"F":F,"A":S,"T":T}
masks={k:np.isin(names,d.index) for k,d in traits.items()};common=masks["F"]&masks["A"]&masks["T"]
cohorts={"FAT":(common,["F","A","T"]),"F_all":(masks["F"],["F"]),"A_all":(masks["A"],["A"])}
roster_info={k:int(v.sum()) for k,v in masks.items()}|{"FAT":int(common.sum())}
print("FD35 exact MDD trait census",roster_info,flush=True)
# MDD exact geographic neighbors, both guards on same candidate graph.
regions=["Africa","East_Asia","North_America","South_America"]
lookup=np.full(tuple(A["shape"]),-1,np.int32);lookup[row,col]=np.arange(len(row))
aa=[];bb=[];offsets=[]
for k in [4,8,16,24]:
 for dr,dx in [(0,k),(k,0),(k,k),(k,-k)]:
  i=np.flatnonzero(np.isin(reg,regions)&(row%2==phase)&(col%2==phase)&(row+dr<lookup.shape[0])&(col+dx>=0)&(col+dx<lookup.shape[1]))
  j=lookup[row[i]+dr,col[i]+dx];ok0=j>=0;i=i[ok0];j=j[ok0]
  ok0=(reg[i]==reg[j])&(row[i]//40==row[j]//40)&(col[i]//40==col[j]//40)
  aa.extend(i[ok0]);bb.extend(j[ok0]);offsets.extend([f"{dr}:{dx}"]*int(ok0.sum()))
aa=np.array(aa,int);bb=np.array(bb,int);offsets=np.array(offsets)
req(len(set(zip(aa,bb)))==len(aa),"unique pairs")
req(np.all(row[aa]%2==phase) and np.all(col[bb]%2==phase) and len(set(offsets))==16,"V85 phase/offset")
# V85 admission and turnover census on all map taxa (no trait screen).
v85=[]
for guard0 in ["guard24","guard12"]:
 q0=M[guard0]
 for rr0 in regions:
  ee=np.flatnonzero(reg[aa]==rr0);ad=tw=0
  for st in range(0,len(ee),4096):
   ii=ee[st:st+4096];u=q0[:,aa[ii]].T;v0=q0[:,bb[ii]].T;known=(u!=0)&(v0!=0);p0=(u==1)&known;p1=(v0==1)&known
   ok0=(known.sum(1)>=128)&(p0.sum(1)>=5)&(p1.sum(1)>=5)
   ad+=int(ok0.sum());tw+=int((ok0&(p0&~p1).any(1)&(p1&~p0).any(1)).sum())
  v85.append(dict(guard=guard0,region=rr0,pairs=ad,two_sided=tw))
if phase==0:
 vv=[v for v in v85 if v["guard"]=="guard24"]
 req(sum(v["pairs"] for v in vv)==165527 and sum(v["two_sided"] for v in vv)==7939,"V85 exact primary pair census")
print("FD35B V85 census",phase,v85,flush=True)
# Profile independent of animal traits: 16 absolute bins; no clipping or q.
v=np.asarray(V["values"],float);p=E["mean_PAVD"].astype(float);req(v.shape==(len(row),11) and p.shape==(len(row),16) and np.isfinite(p).all() and np.all(p>=0) and np.all(p.sum(1)>0),"profile")
p/=p.sum(1,keepdims=True);close(p.sum(1),np.ones(len(row)))
H=np.expm1(v[:,0]);P=np.sqrt(p);entropy=-xlogy(p,p).sum(1)/np.log(16);req(np.isfinite(v).all() and np.all(H>0),"environment")
conv=np.column_stack([v[:,2:8],v[:,0],v[:,8:10],v[:,1],np.log1p(E["integrated_density_index"]),E["foliage_center_m"]/H])
# Scales are fixed physical coordinate gradients; train RMS later.
rc=np.column_stack([row,col]).astype(float);dr=rc[bb]-rc[aa];mid=(rc[bb]+rc[aa])/2
geo=np.column_stack([dr,(dr[:,:,None]*mid[:,None,:]).reshape(-1,4)])
def traitmat(mask,dom):
 ns=names[mask];Z=traits[dom].loc[ns].to_numpy(float);Z-=Z.mean(0);scale=np.sqrt(np.mean(np.sum(Z*Z,axis=1)));req(scale>0,"trait scale");Z/=scale
 gen=np.array([s.split("_")[0] for s in ns]);G=np.empty_like(Z)
 for s in np.unique(gen):G[gen==s]=Z[gen==s].mean(0)
 return Z,G,Z-G
def build(guard,cohort,minimum):
 mask,ds=cohorts[cohort];k0=np.flatnonzero(mask);q=M[guard]
 if len(k0)<5:return None,[],[]
 mats={d:traitmat(mask,d) for d in ds}
 rows=[];responses={d:[] for d in ds};census={r:dict(candidate=0,known=0,richness=0,coverage=0,two_sided=0) for r in regions}
 for r0 in regions:
  e0=np.flatnonzero(reg[aa]==r0)
  for lo in range(0,len(e0),4096):
   ii=e0[lo:lo+4096];i=aa[ii];j=bb[ii];u=q[:,i].T;w=q[:,j].T;known=(u!=0)&(w!=0)
   up=(u==1)&known;wp=(w==1)&known
   all1=up.sum(1);all2=wp.sum(1);u=up[:,mask];w=wp[:,mask];n1=u.sum(1);n2=w.sum(1)
   loss=u&~w;gain=w&~u;nl=loss.sum(1);ng=gain.sum(1)
   pass1=known.sum(1)>=128;pass2=pass1&(n1>=5)&(n2>=5)
   c1=np.divide(n1,all1,out=np.zeros_like(n1,float),where=all1>0);c2=np.divide(n2,all2,out=np.zeros_like(n2,float),where=all2>0)
   pass3=pass2&(c1>=.5)&(c2>=.5);good=pass3&(nl>=minimum)&(ng>=minimum)
   ce=census[r0]
   for k,v0 in [("candidate",len(ii)),("known",pass1.sum()),("richness",pass2.sum()),("coverage",pass3.sum()),("two_sided",good.sum())]:ce[k]+=int(v0)
   if not good.any():continue
   ii=ii[good];i=i[good];j=j[good];loss=loss[good];gain=gain[good];nl=nl[good];ng=ng[good]
   d=gain/ng[:,None]-loss/nl[:,None];close(d.sum(1),np.zeros(len(d)))
   req(np.all((d>0).sum(1)==ng) and np.all((d<0).sum(1)==nl),"direction")
   rows.append(pd.DataFrame(dict(edge=ii,a=i,b=j,region=r0,block40=[f"{r0}:{x//40}:{y//40}" for x,y in zip(row[i],col[i])],block80=[f"{r0}:{x//80}:{y//80}" for x,y in zip(row[i],col[i])],known=known.sum(1)[good],n1=n1[good],n2=n2[good],all1=all1[good],all2=all2[good],coverage1=c1[good],coverage2=c2[good],loss=nl,gain=ng,offset=offsets[ii])))
   for dom,(Z,G,R) in mats.items():
    Y=d@Z;YG=d@G;YR=d@R;close(Y,YG+YR)
    close(np.sum(Y*Y,axis=1),np.sum(YG*YG,axis=1)+np.sum(YR*YR,axis=1)+2*np.sum(YG*YR,axis=1))
    # independently literal mean differences for three rows per chunk
    for k in range(min(3,len(d))):close(Y[k],Z[gain[k]].mean(0)-Z[loss[k]].mean(0))
    responses[dom].append(np.stack([Y,YG,YR],axis=1))
 if not rows:return None,[dict(region=r,**v) for r,v in census.items()],[]
 z=pd.concat(rows,ignore_index=True);Y={k:np.concatenate(v,axis=0) for k,v in responses.items()}
 sup=[]
 for r0,sub in z.groupby("region"):
  q0=dict(region=r0,edges=len(sub),blocks40=sub.block40.nunique(),blocks80=sub.block80.nunique(),cells=len(set(sub.a)|set(sub.b)))
  q0["admitted"]=bool(q0["edges"]>=50 and q0["blocks40"]>=8 and q0["blocks80"]>=4);sup.append(q0)
 return (z,Y),[dict(region=r,**v) for r,v in census.items()],sup
def weight(z,idx,bl):
 a=z.iloc[idx];levels=["region",bl]+(["block40"] if bl=="block80" else [])+["offset"];w=np.ones(len(a));parents=[]
 for k in levels:
  w/=a.groupby(parents,sort=False)[k].transform("nunique").to_numpy() if parents else a[k].nunique()
  parents.append(k)
 w/=a.groupby(parents,sort=False).region.transform("size").to_numpy()
 close(np.array(w.sum()),np.array(1.));return w
def folds(z,design):
 bl="block80" if design=="spatial80" else "block40";out=[];rg=z.region.to_numpy();blocks=z[bl].to_numpy()
 if design=="region":
  for r0 in sorted(set(rg)):
   te=np.flatnonzero(rg==r0);tr=np.flatnonzero(rg!=r0)
   if len(tr)<100 or len(te)<20 or len(set(blocks[te]))<4 or len(set(rg[tr]))<3:return None,bl
   out.append((r0,tr,te))
 else:
  lab=np.full(len(z),-1,int)
  for r0 in sorted(set(rg)):
   bs=sorted(set(blocks[rg==r0]),key=lambda v:sha(("FD35|"+v).encode()))
   for i,b in enumerate(bs):lab[blocks==b]=i%5
  for k in range(5):
   te=np.flatnonzero(lab==k);ids=np.unique(np.r_[z.a.to_numpy()[te],z.b.to_numpy()[te]])
   mask=np.zeros(tuple(A["shape"]),bool);mask[row[ids],col[ids]]=True;dil=binary_dilation(mask,structure=np.ones((3,3),bool))
   a=z.a.to_numpy();b=z.b.to_numpy();ok=~dil[row[a],col[a]]&~dil[row[b],col[b]]
   tr=np.flatnonzero((lab!=k)&ok)
   if len(tr)<100 or len(te)<20 or len(set(blocks[te]))<4 or len(set(rg[tr]))<3 or set(rg[tr])!=set(rg) or set(rg[te])!=set(rg):return None,bl
   req(not (set(z.a.iloc[tr])|set(z.b.iloc[tr]))&(set(z.a.iloc[te])|set(z.b.iloc[te])),"endpoint leakage");out.append((str(k),tr,te))
 req(np.array_equal(np.sort(np.concatenate([v[2] for v in out])),np.arange(len(z))),"held partition")
 return out,bl
def fit(X,Y,tr,te,w,lam):
 if X.shape[1]==0:return np.zeros((len(te),Y.shape[1]))
 U=X[tr];V0=X[te];sd=np.sqrt(w@(U*U));sd[sd<1e-12]=1.
 U=U/sd;V0=V0/sd
 b=np.linalg.solve(U.T@(w[:,None]*U)+lam*np.eye(U.shape[1]),U.T@(w[:,None]*Y[tr]));req(np.isfinite(b),"ridge")
 return V0@b
# Synthetic sign reversal and independent QR check.
X0=np.array([[1.,2.],[-2,1],[0,1],[3,4]]);Y0=np.c_[X0[:,0],X0[:,1]];tr0=np.arange(3);te0=np.array([3]);w0=np.ones(3)/3
p0=fit(X0,Y0,tr0,te0,w0,.1);Xrev=X0.copy();Xrev[te0]*=-1;close(p0,-fit(Xrev,Y0,tr0,te0,w0,.1))
sd=np.sqrt(w0@(X0[tr0]**2));A0=X0[tr0]/sd
b0=np.linalg.lstsq(np.vstack([A0*np.sqrt(w0[:,None]),np.sqrt(.1)*np.eye(2)]),np.vstack([Y0[tr0]*np.sqrt(w0[:,None]),np.zeros((2,2))]),rcond=None)[0];close(p0,X0[te0]/sd@b0)
support=[];attr=[];decomp=[];score=[];prediction=[];models=["N","G","C","H","P"];comparisons=[("P","C"),("P","N"),("H","C"),("C","G")]
for guard in ["guard24","guard12"]:
 for cohort in cohorts:
  # Strict counts are sensitivity on common roster only.
  for minimum in ([1,2] if cohort=="FAT" else [1]):
   info=dict(phase=phase,guard=guard,cohort=cohort,minimum_crossing=minimum)
   out,census,sup=build(guard,cohort,minimum)
   attr.extend([info|v for v in census]);support.extend([info|v for v in sup])
   if out is None:continue
   z,Y=out;allowed=[v["region"] for v in sup if v["admitted"]];take=z.region.isin(allowed).to_numpy()
   print("FD35 frame",info,"eligible",len(z),"admitted",int(take.sum()),allowed,flush=True)
   # Save original edge support (no species coordinates exported; block aggregates and edge indices in artifact).
   if int(take.sum())<300 or len(allowed)<3:continue
   z=z[take].reset_index(drop=True);Y={d:a0[take] for d,a0 in Y.items()}
   a0=z.a.to_numpy();b0=z.b.to_numpy();ee=z.edge.to_numpy()
   G0=np.column_stack([geo[ee],np.log(z.n2/z.n1),np.log(z.all2/z.all1),z.coverage2-z.coverage1])
   C0=conv[b0]-conv[a0];P0=P[b0]-P[a0];E0=(entropy[b0]-entropy[a0])[:,None]
   for d,y0 in Y.items():
    for r0,zz in z.groupby("region"):
     ii=zz.index.to_numpy();w=weight(z,ii,"block40");Q=np.sum(y0[ii]**2,axis=2)
     a,b,c=w@Q;cross=float(w@(2*np.sum(y0[ii,1]*y0[ii,2],axis=1)));close(np.array(a),np.array(b+c+cross))
     decomp.append(info|dict(domain=d,region=r0,edges=len(ii),raw_norm=float(a),genus_norm=float(b),residual_norm=float(c),cross=cross,zero_residual=float(w@(Q[:,2]<1e-14)),ratio=float(c/a) if a>1e-14 else None))
   for design in ["spatial40","spatial80","region"]:
    fs,bl=folds(z,design)
    support.append(info|dict(region="ALL",design=design,edges=len(z),admitted=fs is not None,regions=len(allowed),folds=[] if fs is None else [{"fold":k,"train":len(tr),"test":len(te)} for k,tr,te in fs]))
    if fs is None:continue
    w=weight(z,np.arange(len(z)),bl)
    for outcome,yi in [("residual",2),("raw",0)]:
     for lam in [.1,.01,1.]:
      all_loss={}
      for dom,y0 in Y.items():
       yy=y0[:,yi];base=np.column_stack([G0,y0[:,1]])
       XX={"N":np.empty((len(z),0)),"G":base,"C":np.column_stack([base,C0]),"H":np.column_stack([base,C0,E0]),"P":np.column_stack([base,C0,P0])}
       L=np.empty((len(z),len(models)))
       for m,mo in enumerate(models):
        pr=np.full_like(yy,np.nan)
        for _,tr,te in fs:pr[te]=fit(XX[mo],yy,tr,te,weight(z,tr,bl),lam)
        req(np.isfinite(pr),"all held predictions")
        L[:,m]=np.sum((yy-pr)**2,axis=1)
       all_loss[dom]=L
      if len(all_loss)==3:all_loss["I3"]=np.mean(np.stack(list(all_loss.values())),axis=0)
      for dom,L in all_loss.items():
       total=w@L
       for mo,ba in comparisons:
        j,k=models.index(mo),models.index(ba);g=L[:,k]-L[:,j]
        table=z[["region",bl,"offset"]+(["block40"] if bl=="block80" else [])].copy();table["gain"]=g
        # Aggregate equal offsets within 40-block, then nested blocks.
        bt=table.groupby(["region",bl]+(["block40"] if bl=="block80" else [])+["offset"],as_index=False).gain.mean()
        if bl=="block80":bt=bt.groupby(["region",bl,"block40"],as_index=False).gain.mean()
        bt=bt.groupby(["region",bl],as_index=False).gain.mean();rt=bt.groupby("region").gain.mean()
        value=float(w@g);close(np.array(value),np.array(rt.mean()))
        fg=[float(weight(z,te,bl)@g[te]) for _,_,te in fs];loo=(rt.sum()-rt)/(len(rt)-1)
        q=info|dict(design=design,domain=dom,outcome=outcome,lam=lam,model=mo,baseline=ba,edges=len(z),regions=len(allowed),mse=float(total[j]),baseline_mse=float(total[k]),gain=value,relative_gain=value/float(total[k]) if total[k]>1e-14 else None,positive_folds=int(sum(v>1e-12 for v in fg)),folds=len(fs),positive_blocks=int((bt.gain>1e-12).sum()),blocks=len(bt),positive_regions=int((rt>1e-12).sum()),region_gains={str(k):float(v) for k,v in rt.items()},omit_region_min=float(loo.min()))
        score.append(q)
        if cohort=="FAT" and minimum==1 and lam==.1 and outcome=="residual" and mo=="P" and ba=="C":
         for r in bt.itertuples():prediction.append(info|dict(design=design,domain=dom,region=r.region,block=getattr(r,bl),gain=float(r.gain)))
    print("FD35 scored",info,design,flush=True)
D=pd.DataFrame(score);pd.DataFrame(support).to_csv(O/"support.csv",index=False);pd.DataFrame(attr).to_csv(O/"attrition.csv",index=False);pd.DataFrame(decomp).to_csv(O/"decomposition.csv",index=False);D.to_csv(O/"scores.csv",index=False);pd.DataFrame(prediction).to_csv(O/"primary_block_gains.csv",index=False)
def clean(x):return json.loads(x.to_json(orient="records"))
def gate(dom):
 if not len(D):return False
 s=D.query("cohort=='FAT' and minimum_crossing==1 and outcome=='residual' and domain==@dom and model=='P' and baseline in ['C','N']")
 p=s.query("guard=='guard24' and lam==.1")
 if len(p)!=6 or not (p.regions>=4).all() or not (p.gain>0).all():return False
 q=p[p.baseline=="C"];sp=q[q.design!="region"];re=q[q.design=="region"]
 return bool((sp.positive_folds>=4).all() and (sp.positive_blocks/sp.blocks>=.6).all() and (re.positive_regions>=3).all() and (q.omit_region_min>0).all() and len(s)==36 and (s.gain>0).all())
primary=D.query("minimum_crossing==1 and lam==.1 and outcome=='residual' and model=='P'") if len(D) else D
sens=[]
if len(D):
 for key,q in D.query("model=='P' and baseline=='C'").groupby(["cohort","minimum_crossing","domain","outcome"]):
  sens.append(dict(zip(["cohort","minimum_crossing","domain","outcome"],[str(key[0]),int(key[1]),str(key[2]),str(key[3])]))|dict(rows=len(q),positive=int((q.gain>0).sum()),min_relative_gain=float(q.relative_gain.min()) if q.relative_gain.notna().any() else None,max_relative_gain=float(q.relative_gain.max()) if q.relative_gain.notna().any() else None))
res=dict(status="COMPLETE_LONGER_DISPLACEMENT_MAPPED_REPLACEMENT",phase=phase,v85_census=v85,map_taxa=len(names),native_cells=len(row),candidate_edges=len(aa),trait_rosters=roster_info,checks=checks,max_error=err,source_hashes=PINS,support=support,attrition=attr,primary=clean(primary),decomposition=decomp,sensitivity=sens,gates={d:gate(d) for d in ["F","A","T","I3"]},score_rows=len(D),limits="Fine expert map labels, not actual occurrence/flight height. Two-sided conditional mapped replacement only. Same trait cohort genus means, no causal partition or independent ecology validation.")
(O/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
print("FD35B_RESULT "+json.dumps(res,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
