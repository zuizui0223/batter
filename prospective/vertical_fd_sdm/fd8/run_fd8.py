"""FD8: fixed-model detection sensitivity; conditional identification, not calibrated height use."""
from pathlib import Path
import hashlib,zipfile,json,itertools
import numpy as np,pandas as pd
from scipy.stats import beta
from scipy.special import logit,expit
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent; ROOT=P.parent; O=P/'results'; O.mkdir(exist_ok=True)
PIN={'fd4/b4_rows.tsv':'9f1ff6051f08708ce0f41454b8d7c29be16ed9251ce3fd142240cdafb64e255b','fd4/results/source_support.csv':'e32b575810217940f672b919ee19bb9d54dc35b9e9cb763c59d4fe809af64513','fd4/results/primary_predictions.csv':'c0652003101a91e60cf8297cb045a4704aed150f329d10b5c1d327d05a146d24','fd4/results/receipt.json':'bef6d79cac75e04f0a2dc21efe0c6b4a7149ed40f2916572901aedbe37b931eb'}
def sha(p):return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
for p,h in PIN.items():assert sha(ROOT/p)==h,p
for name,h in [('bat_vertical_fd_FD4.zip','d941acc5c552215ce85014cf0db99be58fa3e4b53c64bd5f7ad214c920413fbd'),('crane-physical-lsa-crosswalk.zip','fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09')]:
 z=Path('/mnt/data')/name;assert sha(z)==h;assert zipfile.ZipFile(z).testzip() is None
r=pd.read_csv(ROOT/'fd4/results/source_support.csv');pr=pd.read_csv(ROOT/'fd4/results/primary_predictions.csv'); keys=['forest','condition','species']; models=['P0','P2','P3']; KLIST=[1,1.5,2,3,5,10]
raw=pd.read_csv(ROOT/'fd4/b4_rows.tsv',sep='\t');assert len(raw)==72 and raw.low.sum()==2659 and raw.high.sum()==1163
assert r[keys+['low','high']].equals(raw[keys+['low','high']]);assert not r.duplicated(keys).any();assert (r.n==r.low+r.high).all()
pr['eta']=logit(pr.predicted);wide=pr.pivot(index=keys,columns=['mode','model'],values='eta'); obs=pr.groupby(keys)['observed'].first(); checks=0;maxerr=0.
def check(a,b,tol=1e-10):
 global checks,maxerr
 a,b=np.asarray(a),np.asarray(b);v=float(np.max(np.abs(a-b)));checks+=a.size;maxerr=max(maxerr,v);assert v<tol,(a,b,v)
for _,g in wide.groupby(level=['forest','condition']):
 for m in models:
  x=g['conditional',m].to_numpy();y=g['uncalibrated',m].to_numpy();check(x-x.mean(),y-y.mean())
E=wide['uncalibrated'].reset_index();r=r.merge(E,on=keys,how='left',validate='one_to_one');r=r.merge(obs.rename('obs').reset_index(),on=keys,how='left');
# CP intervals are in probability scale; allow infinite logit at 0/1.
def bounds(y,n,alpha):
 lo=np.zeros(len(y));hi=np.ones(len(y));i=y>0;j=y<n;lo[i]=beta.ppf(alpha/2,y[i],n[i]-y[i]+1);hi[j]=beta.ppf(1-alpha/2,y[j]+1,n[j]-y[j]);return logit(lo),logit(hi)
def req(l,u,eta):
 a=float(np.max(l-eta));b=float(np.min(u-eta));k=max(0.,(a-b)/2);return k,a,b
panels=[];pairs=[];repeated=[];beta_demo=[];support=[];traitzip=zipfile.ZipFile('/mnt/data/crane-physical-lsa-crosswalk.zip');tr=pd.read_csv(traitzip.open('primary_LSA_physical.csv'));print('trait columns',tr.columns.tolist());
# Actual species trait data for numerical nonidentification illustration.
namecol=next(c for c in ['scientificName.iucn'] if c in tr.columns);tr[namecol]=tr[namecol].str.lower().str.replace(' ','_',regex=False);tr=tr.set_index(namecol);Z=np.log(tr[['AR','WL_N_m2','mass_g_physical']]);Z=(Z-Z.mean())/Z.std(ddof=0)
for setting,nmin,novel in [('primary',5,False),('count10',10,False),('novel_genus',5,True)]:
 s=r[r.trait&r.tree&(r.n>=nmin)&((not novel)|r.novel_genus)].copy();s=pd.concat([g for _,g in s.groupby(['forest','condition']) if len(g)>=3 and min(g.low.sum(),g.high.sum())>0]);assert s[models].notna().all().all();check(s.obs,s.high/s.n)
 support.append(dict(setting=setting,forests=s.forest.nunique(),panels=s.groupby(['forest','condition']).ngroups,rows=len(s),taxa=s.species.nunique(),captures=int(s.n.sum()),zero_low=int((s.low==0).sum()),zero_high=int((s.high==0).sum())))
 for ci in ['global','panel']:
  per=[]
  for (f,c),g in s.groupby(['forest','condition']):
   g=g.sort_values('species');ns=g.species.tolist();y=g.high.to_numpy();n=g.n.to_numpy();l,u=bounds(y,n,.05/(len(s) if ci=='global' else len(g)));point=logit((y+.5)/(n+1));
   for m in models:
    eta=g[m].to_numpy();kp,_,_=req(point,point,eta);kk,a,b=req(l,u,eta);check(kk, max(0,(a-b)/2));
    # Feasibility of common intercept b on all intervals expanded by +/- log K.
    for K in KLIST:
     t=np.log(K); feasible=np.max(l-eta-t)<=np.min(u-eta+t)+1e-12;assert feasible==(t>=kk-1e-12);checks+=1
    b0=(a+b)/2 if kk>0 else np.clip(0,a,b);assert np.all(b0+eta+kk>=l-1e-10) and np.all(b0+eta-kk<=u+1e-10);checks+=2*len(g)
    if kk>1e-7:assert np.max(l-eta-(kk-1e-7))>np.min(u-eta+(kk-1e-7));checks+=1
    panels.append(dict(setting=setting,interval=ci,forest=f,condition=c,model=m,n_species=len(g),K_point=np.exp(kp),K_interval=np.exp(kk),logK=kk,common_intercept_witness=b0,**{f'compatible_K{K}':bool(np.log(K)>=kk-1e-12) for K in KLIST}))
   for i,j in itertools.combinations(range(len(g)),2):
    pl=float(l[i]-u[j]);pu=float(u[i]-l[j]);pdiff=float(point[i]-point[j]);rec=dict(setting=setting,interval=ci,forest=f,condition=c,s1=ns[i],s2=ns[j],lower=pl,upper=pu,point=pdiff,**{m:float(g[m].iloc[i]-g[m].iloc[j]) for m in models});per.append(rec)
    for K in KLIST:
     b=2*np.log(K);direction=1 if pl>b else -1 if pu < -b else 0
     for m in ['P2','P3']:
      pred=rec[m];score=(.5 if abs(pred)<=1e-12 else float(np.sign(pred)==direction)) if direction else np.nan
      pairs.append(dict(**rec,K=K,model=m,direction=direction,score=score))
   if setting=='primary' and ci=='global':
    z=Z.loc[ns].to_numpy();d=cdist(z,z);a=np.ones(len(g))/len(g);gamma=a@d@a
    for shift in [0,5,10,20]:
     q=expit(point-shift);joint=a[:,None]*np.c_[1-q,q];w=joint.sum(0);within=sum(joint[:,i]@d@joint[:,i]/w[i] for i in range(2));bfrac=max(0,(gamma-within)/gamma);check(logit(q)+shift,point,tol=1e-6);beta_demo.append(dict(forest=f,condition=c,common_offset=shift,beta_fraction=bfrac,mean_latent_upper=q.mean()))
  for (s1,s2),rr in pd.DataFrame(per).groupby(['s1','s2']):
   for x,z in itertools.combinations(rr.to_dict('records'),2):
    if x['forest']==z['forest']:continue
    lo=x['lower']-z['upper'];hi=x['upper']-z['lower'];pt=x['point']-z['point'];assert lo<=hi;checks+=1
    for K in KLIST:
     direction=1 if lo>4*np.log(K) else -1 if hi< -4*np.log(K) else 0
     repeated.append(dict(setting=setting,interval=ci,s1=s1,s2=s2,forest1=x['forest'],condition1=x['condition'],forest2=z['forest'],condition2=z['condition'],lower=lo,upper=hi,point=pt,K=K,direction=direction))
S=pd.DataFrame(support);assert S.iloc[0][['forests','panels','rows','taxa','captures']].tolist()==[10,11,67,22,3700];S.to_csv(O/'support.csv',index=False)
A=pd.DataFrame(panels);B=pd.DataFrame(pairs);C=pd.DataFrame(repeated);D=pd.DataFrame(beta_demo);A.to_csv(O/'panel_compatibility.csv',index=False);B.to_csv(O/'pair_scores.csv',index=False);C.to_csv(O/'repeated_pair_scores.csv',index=False);D.to_csv(O/'beta_nonidentification.csv',index=False)
# Equal forest weight; conditions within forests averaged.
rows=[]
for (setting,ci,m),g in A.groupby(['setting','interval','model']):
 for K in KLIST:
  c=f'compatible_K{K}';rows.append(dict(setting=setting,interval=ci,model=m,K=K,panels=len(g),compatible_panels=int(g[c].sum()),forest_equal_compatible=g.groupby('forest')[c].mean().mean(),median_K_interval=g.K_interval.median(),median_K_point=g.K_point.median()))
summary=pd.DataFrame(rows);summary.to_csv(O/'compatibility_summary.csv',index=False)
prsum=[]
for (setting,ci,m,K),g in B.groupby(['setting','interval','model','K']):
 h=g[g.direction!=0];prsum.append(dict(setting=setting,interval=ci,model=m,K=K,pairs=len(g),robust_pairs=len(h),forests=h.forest.nunique(),forest_equal_concordance=h.groupby(['forest','condition']).score.mean().groupby('forest').mean().mean()))
PS=pd.DataFrame(prsum);PS.to_csv(O/'pair_summary.csv',index=False)
repsum=[]
for (setting,ci,K),g in C.groupby(['setting','interval','K']):
 h=g[g.direction!=0];repsum.append(dict(setting=setting,interval=ci,K=K,instances=len(g),unique_species_pairs=g[['s1','s2']].drop_duplicates().shape[0],forest_pairs=g[['forest1','forest2']].drop_duplicates().shape[0],robust_instances=len(h),robust_species_pairs=h[['s1','s2']].drop_duplicates().shape[0],robust_forest_pairs=h[['forest1','forest2']].drop_duplicates().shape[0],forest_pair_equal_robust=g.assign(robust=g.direction!=0).groupby(['forest1','forest2']).robust.mean().mean()))
RS=pd.DataFrame(repsum);RS.to_csv(O/'repeated_pair_summary.csv',index=False)
receipt=dict(status='PARTIAL_IDENTIFICATION_ONLY_NO_CALIBRATION',frozen_protocol_commit='5f45a32c8fb0ee1863f9a5e303b423f9b0eae550',input_hashes=PIN,checks=checks,max_error=maxerr,primary_support=support[0],scope='Fixed archived capture strata, hypothetical relative detection bounds, arbitrary common offset; no new independent surveys, no geographic calibration.',gate=False)
(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(S.to_string(index=False));print(summary.query("setting=='primary' and interval=='global'").to_string(index=False));print(PS.query("setting=='primary' and interval=='global'").to_string(index=False));print(RS.query("setting=='primary' and interval=='global'").to_string(index=False));print(D.groupby('common_offset').beta_fraction.agg(['mean','max']));print(receipt)
