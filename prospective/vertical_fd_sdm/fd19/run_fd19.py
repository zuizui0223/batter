"""FD19: observed trajectory localization ranges vs unknown selection. No density calibration."""
from pathlib import Path
import sys, json, hashlib, zipfile, itertools
import numpy as np, pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import beta as betadist
from scipy.optimize import minimize
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
DATA=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
OUT=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'results';OUT.mkdir(parents=True,exist_ok=True)
PINS={'fd18-source-intake.zip':'0f858a257bf7dfb3326d64d35e3c2c48953c2d3b3cf42fe29e298a54d8187907','bat_vertical_fd_FD18.zip':'422ee363a78a8c700b315b32c9b364586c89a8c87463c07cbd46ef004e898916','crane-physical-lsa-crosswalk.zip':'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','bat_vertical_fd_FD12.zip':'3224f03463f456023ee7f70a8847579587a65769b7aa5801e05d21b52edb77cf','bat_vertical_fd_FD16.zip':'89d4e9d586f9d2fed65590ac72029306a48802447031d240957b9233f9f63cad'}
sha=lambda b:hashlib.sha256(b).hexdigest()
checks=0;maxerr=0.
def eq(a,b,tol=1e-10):
 global checks,maxerr
 a,b=np.asarray(a,float),np.asarray(b,float);assert a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all()
 e=float(np.max(np.abs(a-b))) if a.size else 0.;assert e<=tol,(e,a,b);checks+=a.size;maxerr=max(maxerr,e)
def az(n):
 p=DATA/n;assert sha(p.read_bytes())==PINS[n],n
 z=zipfile.ZipFile(p);assert z.testzip() is None
 if 'manifest.json' in z.namelist():
  j=json.loads(z.read('manifest.json'));j=j['files'] if isinstance(j,dict) else j
  for x in j:
   if x['path'] in z.namelist():assert sha(z.read(x['path']))==x['sha256'],x['path']
 return z
Z={n:az(n) for n in PINS};z=Z['fd18-source-intake.zip']
for f in json.loads(z.read('receipt.json'))['records']:assert sha(z.read(f['name']))==f['sha256']
assert hashlib.md5(z.read('solar.csv')).hexdigest()=='60ce63b79fd8a5b9bc4771997de97839'
b=pd.read_csv(z.open('solar.csv'),sep=';',decimal=',');assert b.shape==(15346,21);source_positions=len(b)
for k in 'xyz':assert (b[f'-d{k} (m)']<=b[f'{k} (m)']).all() and (b[f'{k} (m)']<=b[f'+d{k} (m)']).all()
ID='Trajectory_identifier';cols=['id_site','typeSite','date','Species_corrected','guild'];assert b.groupby(ID)[cols].nunique().eq(1).all().all()
t=b.groupby(ID).agg(n=('z (m)','size'),z=('z (m)','median'),lo=('-dz (m)','median'),hi=('+dz (m)','median'),**{c:(c,'first') for c in cols}).reset_index();assert len(t)==1319
p=pd.read_csv(Z['bat_vertical_fd_FD18.zip'].open('results/solar_trajectory_medians.csv'));p=p.set_index(ID).loc[t[ID]];eq(t[['n','z','lo','hi']],p[['n','z','lo','hi']]);assert t.id_site.to_list()==p.id_site.to_list()
assert (t.lo<=t.z).all() and (t.z<=t.hi).all()
# fixed source label bridge for exact taxa explicitly listed by original authors.
MAP={'Pipkuh':'pipistrellus_kuhlii','Pipnat':'pipistrellus_nathusii','Pippip':'pipistrellus_pipistrellus','Pippyg':'pipistrellus_pygmaeus','Nyclei':'nyctalus_leisleri','Pleaus':'plecotus_austriacus'}
support=pd.read_csv(Z['bat_vertical_fd_FD16.zip'].open('results/species_support.csv')).set_index('species');names=sorted(support.index[support.three_domains]);assert len(names)==146
matched={k:v for k,v in MAP.items() if v in names};assert len(matched)==5
norm=lambda x:x.str.strip().str.lower().str.replace(r'\s+','_',regex=True)
f=pd.read_csv(Z['crane-physical-lsa-crosswalk.zip'].open('primary_LSA_physical.csv'));f.index=norm(f['scientificName.iucn']);F=np.log(f[['AR','WL_N_m2','mass_g_physical']]);F=(F-F.mean())/F.std(ddof=0)
a=pd.read_csv(Z['global-acoustic-traits-329.zip'].open('candidate_table.csv'));a.index=norm(a.Species);A=np.log(a[['PF','Band','Call  Dur']]);A=(A-A.mean())/A.std(ddof=0);assert len(F)==280 and len(A)==329 and F.index.is_unique and A.index.is_unique
D0=pd.read_csv(Z['bat_vertical_fd_FD12.zip'].open('results/diet_support.csv')).set_index('species');DC=['Diet-'+x for x in ['Inv','Vend','Vect','Vfish','Vunk','Scav','Fruit','Nect','Seed','PlantO']];T=np.sqrt(D0[DC]/100)/np.sqrt(2)
means=json.loads(Z['bat_vertical_fd_FD12.zip'].read('results/macro_receipt.json'))['macro']['primary']['distinct_pair_distance_means']
for i,X in enumerate([F,A,T]):
 d=cdist(X.loc[names],X.loc[names]);eq(d[np.triu_indices(len(names),1)].mean(),means[i]);assert np.isfinite(d).all()
@lru_cache(None)
def distances(codes):
 s=[matched[k] for k in codes];df=cdist(F.loc[s],F.loc[s]);da=cdist(A.loc[s],A.loc[s]);dt=cdist(T.loc[s],T.loc[s]);return {'F':df,'A':da,'I2':(df/means[0]+da/means[1])/2,'T':dt}
# For a fixed roster, q is the high-stratum fraction. Rao between-stratum component is convex.
def mat(d):
 n=len(d);j=np.eye(n)-np.ones((n,n))/n;c=-j@d@j/2;c=(c+c.T)/2;assert np.linalg.eigvalsh(c).min()>-1e-10
 return c,d.mean()
def valuegrad(q,c):
 q=np.asarray(q);n=len(q);w=q.mean();h=w*(1-w)
 if h<=1e-15:return 0.,np.zeros(n)
 s=float(q@c@q);v=2*s/(n*n*h)
 return max(v,0.),2/(n*n)*(2*c@q/h-s*(1-2*w)/(n*h*h))
def direct(q,d):
 q=np.asarray(q);n=len(q);g=d.mean();al=0.
 for p in [q,1-q]:
  if p.sum()>0:al+=p.sum()/n*((p/p.sum())@d@(p/p.sum()))
 return g-al
@lru_cache(None)
def vertex_bits(n):return np.asarray(list(itertools.product([0,1],repeat=n)))
def bounds(l,u,c,d):
 l=np.asarray(l);u=np.asarray(u);assert (l<=u+1e-14).all()
 v=l+vertex_bits(len(l))*(u-l);w=v.mean(1);den=w*(1-w);s=np.einsum('bi,ij,bj->b',v,c,v);vals=np.divide(2*s/len(l)**2,den,out=np.zeros(len(v)),where=den>1e-15).clip(0,None);imax=vals.argmax();upper=float(vals[imax]);eq(upper,direct(v[imax],d))
 if max(l)<=min(u)+1e-14:return 0.,0.,upper,0.,np.repeat(max(l),len(l)),v[imax]
 fun=lambda q:valuegrad(q,c)
 x=(l+u)/2
 r=minimize(fun,x,jac=True,method='L-BFGS-B',bounds=list(zip(l,u)),options={'ftol':1e-15,'gtol':1e-11,'maxiter':500,'maxls':40})
 x=np.clip(r.x,l,u);val,grad=fun(x);cert=max(0.,val+float(grad@(np.where(grad>=0,l,u)-x)))
 if val-cert>1e-8:
  r2=minimize(fun,x,jac=True,method="SLSQP",bounds=list(zip(l,u)),options={"ftol":1e-14,"maxiter":1000});xx=np.clip(r2.x,l,u);vv,gg=fun(xx);cc=max(0.,vv+float(gg@(np.where(gg>=0,l,u)-xx)));
  if cc>cert: x,val,grad,cert=xx,vv,gg,cc
 # numerical slack to preserve conservative lower bound
 cert=max(0.,cert-1e-12);gap=val-cert;assert val<=upper+1e-9;eq(val,direct(x,d));return cert,val,upper,gap,x,v[imax]
@lru_cache(None)
def cp(k,n,tail):return (0. if k==0 else float(betadist.ppf(tail,k,n-k+1)),1. if k==n else float(betadist.ppf(1-tail,k+1,n-k)))
def rw(l,u,k):return l/(l+k*(1-l)), k*u/(k*u+1-u)
KS=[1,1.25,2,3,5,10];SETTINGS=[('primary',3,5,5.),('z2',3,5,2.),('z10',3,5,10.),('points1',1,5,5.),('points5',5,5,5.),('tracks3',3,3,5.),('tracks10',3,10,5.)]
# Separately preserve track-level localization width; not a truth-calibrated error SD.
wrows=[]
for mp in [1,3,5]:
 for lab,h in t[t.n>=mp].groupby('guild'):
  v=h.hi-h.lo;wrows.append(dict(min_points=mp,guild=lab,tracks=len(h),sites=h.id_site.nunique(),z_median=h.z.median(),width_median=v.median(),width_q90=v.quantile(.9)))
pd.DataFrame(wrows).to_csv(OUT/'localization_width.csv',index=False)
# per-stratum threshold fractions from actual intervals, no cross-site comparison.
def high(h,z):return int((h.lo>z).sum()),int((h.z>z).sum()),int((h.hi>z).sum()),len(h)
def auc(x,y):
 delta=np.asarray(x)[:,None]-np.asarray(y)[None,:];return float(((delta>0)+.5*(delta==0)).mean())
guilds=[];fractions=[];fdr=[];rng=np.random.default_rng(20261204);maxgap=0.;nlarge=0
for setting,mp,mt,z0 in SETTINGS:
 for site,st in t[t.n>=mp].groupby('id_site'):
  G={k:h for k,h in st.groupby('guild') if len(h)>=mt and k in ['LRE','MRE','SRE']}
  for g1,g2 in [('LRE','MRE'),('LRE','SRE'),('MRE','SRE')]:
   if g1 not in G or g2 not in G:continue
   a,b=G[g1],G[g2];a0,am,a1,an=high(a,z0);b0,bm,b1,bn=high(b,z0)
   p=am/an-bm/bn;au=auc(a.z,b.z);al=auc(a.lo,b.hi);ah=auc(a.hi,b.lo);assert al<=au+1e-12<=ah+1e-12
   for mode in ['ranges','nominal_count']:
    if mode=='ranges':al0,au0,bl0,bu0=a0/an,a1/an,b0/bn,b1/bn
    else:al0=cp(a0,an,.05/4)[0];au0=cp(a1,an,.05/4)[1];bl0=cp(b0,bn,.05/4)[0];bu0=cp(b1,bn,.05/4)[1]
    last=None
    for k in KS:
     ll,uu=rw(al0,au0,k);rl,ru=rw(bl0,bu0,k);lo=ll-ru;hi=uu-rl;assert lo<=p+1e-12<=hi+1e-12
     if last:assert lo<=last[0]+1e-12 and hi>=last[1]-1e-12
     last=(lo,hi)
     guilds.append(dict(setting=setting,site=site,pair=g1+'-'+g2,n1=an,n2=bn,threshold=z0,mode=mode,K=k,point_diff=p,lower=lo,upper=hi,auc=au,auc_lo=al,auc_hi=ah,robust_positive=lo>1e-12,robust_negative=hi< -1e-12))
  st=st[st.Species_corrected.isin(matched)];H={k:h for k,h in st.groupby('Species_corrected') if len(h)>=mt};codes=tuple(sorted(H))
  if len(codes)<3:continue
  n=len(codes);h=np.array([high(H[c],z0) for c in codes],float);l,mid,u=h[:,:3].T/h[:,3];dists=distances(codes)
  for i,code in enumerate(codes):fractions.append(dict(setting=setting,site=site,code=code,species=matched[code],n=int(h[i,3]),low_count=int(h[i,0]),point_count=int(h[i,1]),upper_count=int(h[i,2]),l=l[i],q=mid[i],u=u[i]))
  for mode in ['ranges','nominal_count']:
   if mode=='ranges':L,U=l,u
   else:
    L=np.array([cp(int(k),int(m),.05/(2*n))[0] for k,m in zip(h[:,0],h[:,3])]);U=np.array([cp(int(k),int(m),.05/(2*n))[1] for k,m in zip(h[:,2],h[:,3])])
   for dom,d in dists.items():
    c,g=mat(d);point=valuegrad(mid,c)[0];eq(point,direct(mid,d));prev=None
    for k in KS:
     ll,uu=rw(L,U,k);lo,mn,hi,gap,minq,maxq=bounds(ll,uu,c,d);maxgap=max(maxgap,gap);nlarge+=gap>1e-7
     assert lo<=point+1e-9 and hi>=point-1e-9;assert hi<=g+1e-9
     if prev:assert lo<=prev[0]+1e-7 and hi>=prev[1]-1e-9,(setting,site,mode,dom,k,ll,uu,lo,mn,hi,gap,prev)
     prev=(lo,hi)
     # independent direct Rao evaluation at 20 deterministic random feasible vectors
     for vec in rng.uniform(ll,uu,size=(20,n)):
      vv=direct(vec,d);assert lo-1e-9<=vv<=hi+1e-9;eq(vv,valuegrad(vec,c)[0])
     fdr.append(dict(setting=setting,site=site,n=n,tracks=int(h[:,3].sum()),species=';'.join(matched[c] for c in codes),domain=dom,mode=mode,K=k,gamma=g,point_beta=point,lower_beta=lo,feasible_min_beta=mn,upper_beta=hi,optimality_gap=gap,box_l=json.dumps(ll.tolist()),box_u=json.dumps(uu.tolist()),min_q=json.dumps(minq.tolist()),max_q=json.dumps(maxq.tolist()),point_fraction=point/g if g>1e-12 else np.nan,lower_fraction=lo/g if g>1e-12 else np.nan,upper_fraction=hi/g if g>1e-12 else np.nan))
G=pd.DataFrame(guilds);Q=pd.DataFrame(fractions);V=pd.DataFrame(fdr);G.to_csv(OUT/'guild_site_bounds.csv',index=False);Q.to_csv(OUT/'species_threshold_support.csv',index=False);V.to_csv(OUT/'trait_fd_site_bounds.csv',index=False)
GS=G.groupby(['setting','pair','mode','K']).agg(sites=('site','nunique'),point_diff=('point_diff','mean'),lower=('lower','mean'),upper=('upper','mean'),positive=('robust_positive','sum'),negative=('robust_negative','sum'),auc=('auc','mean'),auc_lo=('auc_lo','mean'),auc_hi=('auc_hi','mean')).reset_index();GS.to_csv(OUT/'guild_summary.csv',index=False)
VS=V.groupby(['setting','domain','mode','K']).agg(sites=('site','nunique'),defined=('point_fraction','count'),point=('point_fraction','mean'),lower=('lower_fraction','mean'),upper=('upper_fraction','mean'),gap=('optimality_gap','max')).reset_index();VS.to_csv(OUT/'trait_fd_summary.csv',index=False)
# Each support row's high count is bounded by the original sorted coordinate arrays.
for r in Q.itertuples(index=False):
 stg=next(x for x in SETTINGS if x[0]==r.setting);h=t[(t.id_site==r.site)&(t.Species_corrected==r.code)&(t.n>=stg[1])];assert len(h)==r.n
 eq([sum(x>stg[3] for x in h.lo),sum(x>stg[3] for x in h.z),sum(x>stg[3] for x in h.hi)],[r.low_count,r.point_count,r.upper_count],0)
receipt={'status':'CONDITIONAL_OBSERVATION_BOUNDS_ONLY_NO_CALIBRATION','protocol':'e6c39c1836f042a6945672cdea4854508a38fd62','pins':PINS,'positions':source_positions,'trajectories':len(t),'matched_names':matched,'min_points3_tracks':int((t.n>=3).sum()),'primary_guild_sites':G.query('setting=="primary" and mode=="ranges" and K==1').groupby('pair').site.nunique().to_dict(),'primary_fd_sites':V.query('setting=="primary" and domain=="I2" and mode=="ranges" and K==1').site.nunique(),'guild_bound_rows':len(G),'fd_bound_rows':len(V),'numeric_checks':checks,'max_error':maxerr,'max_min_certificate_gap':maxgap,'gaps_gt_1e_7':int(nlarge),'limits':['Coordinate bounds relative to microphone 1, not calibrated error coverage or AGL','Reweighting conditional on detected tracks only; no inference about unseen trajectories','Nominal binomial sensitivity not a valid independent-track CI','No height model fit, forest structure or actual detection kernel']}
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2));print('\nGUILD\n',GS.query('setting=="primary"').to_string(index=False));print('\nFD\n',VS.query('setting=="primary" and domain=="I2"').to_string(index=False));print('\nWIDTH\n',pd.DataFrame(wrows).query('min_points==3').to_string(index=False))
