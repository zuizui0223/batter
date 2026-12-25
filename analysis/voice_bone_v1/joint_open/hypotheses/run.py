"""Three exploratory hypotheses, DB v1.2, frozen data and climatology."""
import pathlib,sys,json,itertools
OUT=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
from v12_sensitivity import *
OUT=pathlib.Path(__file__).resolve().parent
from scipy.stats import spearmanr
from scipy.linalg import null_space
d=dedup(a)
d=d[(d.method=='acoustic')&~d.hdc&(d.diet_invertebrate_pct>=90)&d.peak_frequency_khz.notna()].copy()
d['peak']=-np.log(d.peak_frequency_khz);d['dur']=np.log(d.call_duration_ms)
def prep(d,ts,minimum=3):
 d=d.dropna(subset=ts+['q']).copy()
 d=d[d.groupby('panel_id').taxon_key.transform('size')>=minimum].sort_values(['panel_id','taxon_key'])
 n=d.groupby('panel_id').q.transform('size');d['y']=(d.groupby('panel_id').q.rank()-1)/(n-1)-.5
 return d
broad=prep(d,['peak','mass'])
full=prep(d,['peak','lr','lb','dur','mass'])
summary=[]
for label,g in [('all_available',d),('eligible_peak_mass',broad),('complete',full),('all_no_redwood',d[d.landscape_id!='Redwood_CA'])]:
 for m,h in [('record',g),('species',g.groupby('taxon_key').agg(q=('q','mean'),peak_frequency_khz=('peak_frequency_khz','first')).reset_index())]:
  for low,l in h.groupby(h.peak_frequency_khz<=35):
   summary.append([label,m,low,len(l),l.q.mean(),(l.q>.5).mean()])
pd.DataFrame(summary,columns=['sample','weight','at_most_35','n','mean_upper_share','fraction_above_half']).to_csv(OUT/'cut35_descriptive.csv',index=False)
def scale(h,v,ts):
 s=h.drop_duplicates('taxon_key')[ts];return ((h[ts]-s.mean())/s.std()).values,((v[ts]-s.mean())/s.std()).values
def within(d,X):
 return pd.DataFrame(X).groupby(d.panel_id.reset_index(drop=True)).transform(lambda v:v-v.mean()).values
def weights(d):
 n=d.groupby('panel_id').q.transform('size')
 p=d[['landscape_id','panel_id']].drop_duplicates().landscape_id.value_counts()
 return 1/np.sqrt(n*d.landscape_id.map(p)).values
def fit_reml(g,X,terms,lab):
 Q=null_space(dm(g.panel_id).T).T;S=dm(g.taxon_key);A=Q@S;F=dm(g.landscape_id)
 U=[A@cov_of(sorted(g.taxon_key.unique()))@A.T,A@A.T]
 for j in range(min(2,len(terms))):
  V=Q@(F*X[:,j,None]);U.append(V@V.T)
 b,C=reml(Q@X,Q@g.y.values,U);df=min(g.landscape_id.nunique()-1,g.taxon_key.nunique()-len(terms))
 for j,k in enumerate(terms):
  se=np.sqrt(C[j,j]);ci=tdist.ppf(.975,df)*se
  effects.append([lab,k,b[j],b[j]-ci,b[j]+ci,2*tdist.sf(abs(b[j]/se),df),g.landscape_id.nunique(),g.taxon_key.nunique(),len(g)])
 return b,C
def valid_cut(h,c,minsp=8):
 v=h.drop_duplicates('taxon_key').peak_frequency_khz
 return (v<=c).sum()>=minsp and (v>c).sum()>=minsp
def add_col(h,X,variant,c=35):
 f=h.peak_frequency_khz.values
 p=np.log(c/f)
 if variant=='step':return np.c_[X[:,1:],(f<=c).astype(float)]
 if variant=='step_linear':return np.c_[X,(f<=c).astype(float)]
 if variant=='hinge':return np.c_[X,np.maximum(p,0)]
 if variant=='interaction':return np.c_[X,X[:,0]*X[:,1]]
 return X
def mse_train(h,X):
 X=within(h,X);y=h.y.values;w=weights(h)
 if np.linalg.matrix_rank(X)<X.shape[1]:return np.inf,None
 b=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]
 return ((y-X@b)**2*w*w).sum()/(w*w).sum(),b
def loss(h,X,v,V):
 _,b=mse_train(h,X)
 if b is None:return np.nan
 e=(v.y.values-within(v,V)@b)**2
 return pd.Series(e).groupby(v.panel_id.reset_index(drop=True)).mean().mean()
effects=[];cv=[];comb=[]
ts=['lr','peak','lb','dur','mass']; X,_=scale(full,full,ts)
for kind in ['linear','interaction']:
 Z=add_col(full,X,kind);b,C=fit_reml(full,Z,ts+(['lr_x_peak'] if kind=='interaction' else []),'bone_'+kind)
 # Predicted centered rank at simultaneous +/-1 SD, holding other traits at mean.
 for i,j in itertools.product([-1,1],repeat=2):
  x=np.array([i,j,0,0,0]+([i*j] if kind=='interaction' else []))
  se=np.sqrt(x@C@x);comb.append([kind,i,j,x@b,x@b-tdist.ppf(.975,8)*se,x@b+tdist.ppf(.975,8)*se])
for f in full.landscape_id.unique():
 h=full[full.landscape_id!=f];v=full[full.landscape_id==f];X,V=scale(h,v,ts)
 for k in ['linear','interaction']:
  cv.append(['bone',f,k,35,loss(h,add_col(h,X,k),v,add_col(v,V,k))])
pd.DataFrame(comb,columns=['model','bone_sd','low_peak_sd','predicted_rank','lo','hi']).to_csv(OUT/'combination.csv',index=False)
# 35 kHz versus smooth models. Fixed threshold already suggested after seeing data.
for label,g,terms in [('broad',broad,['peak','mass']),('complete',full,['peak','lr','lb','dur','mass']),('broad_no_Redwood',prep(broad[broad.landscape_id!='Redwood_CA'],['peak','mass']),['peak','mass'])]:
 X,_=scale(g,g,terms)
 for mode in ['linear','step','step_linear','hinge']:
  nm=terms if mode=='linear' else terms[1:]+['low35'] if mode=='step' else terms+['low35' if mode=='step_linear' else 'hinge35']
  fit_reml(g,add_col(g,X,mode),nm,label+'_'+mode)
 for f in g.landscape_id.unique():
  h=g[g.landscape_id!=f];v=g[g.landscape_id==f];X,V=scale(h,v,terms)
  for mode in ['linear','step','step_linear','hinge']:
   cv.append([label,f,mode,35,loss(h,add_col(h,X,mode),v,add_col(v,V,mode))])
  candidates=[c for c in range(20,71) if valid_cut(h,c)]
  for mode in ['step_linear','hinge']:
   if not candidates:continue
   c=min(candidates,key=lambda c:mse_train(h,add_col(h,X,mode,c))[0])
   cv.append([label,f,'selected_'+mode,c,loss(h,add_col(h,X,mode,c),v,add_col(v,V,mode,c))])
pd.DataFrame(effects,columns=['model','term','b','lo','hi','p','forests','species','rows']).to_csv(OUT/'effects.csv',index=False)
pd.DataFrame(cv,columns=['sample','held','model','threshold','mse']).to_csv(OUT/'holdout.csv',index=False)
# Climate and physically predicted change in recorder exposure. Reuse ISO routines without running old scenario loops.
src=(OUT.parent/'attenuation/run.py').read_text()
exec(src[src.index('def alpha'):src.index('def exposure')])
cl=[];allcl={}
for p in sorted((OUT/'climate_raw').glob('*.json')):
 v=json.loads(p.read_text())['properties']['parameter'];allcl[p.stem]=v
 T,RH,P=[v[k]['ANN'] for k in ['T2M','RH2M','PS']]
 f=[25,50];a0=alpha(f,T,RH,P)
 rr=radius(a0,80);cl.append([p.stem,T,RH,P,*a0,*rr,rr[0]/rr[1]])
cl=pd.DataFrame(cl,columns=['forest','temperature','rh','pressure','alpha25','alpha50','r25','r50','ratio25_50']);cl.to_csv(OUT/'climate.csv',index=False)
cl=cl.set_index('forest')
# Annual detection-relative proxy: upper less cluttered, all else equal.
# Additional attenuation fixed across sites, not estimated from bat data.
lam=closed_loss(20,70,80,1.12)
regions={f:('SouthAmerica' if f in ['BDFFP','Amana','Nouragues'] else 'NorthAmerica' if f=='Redwood_CA' else 'Europe') for f in cl.index}
mods=[];transfer=[]
for label,g in [('broad',broad),('broad_no_Redwood',broad[broad.landscape_id!='Redwood_CA']),('complete',full)]:
 g=g[g.landscape_id.isin(cl.index)].copy()
 forests=sorted(g.landscape_id.unique());F=dm(g.landscape_id);S=dm(g.taxon_key);P=dm(g.panel_id)
 Q=null_space(np.c_[P,S].T).T
 freqs=g.peak_frequency_khz.values
 # Matrix of possible climate assignments, preserving whole forest as unit.
 fcat=cl.loc[forests]
 low=((g.peak-g.drop_duplicates('taxon_key').peak.mean())/g.drop_duplicates('taxon_key').peak.std()).values
 def metric(T,RH,ps,pow=0):
  a=alpha(freqs,T,RH,ps);r=radius(a,80);rr=radius(a+lam*(freqs/25)**pow,80)
  return 3*np.log(r/rr)
 # Precompute each row under each forest climatology.
 c=fcat[["temperature","rh","pressure"]].values
 row=F.argmax(axis=1)
 proxy=np.column_stack([metric(*v) for v in c])
 air=np.column_stack([np.log(radius(alpha(freqs,*v),80)) for v in c])
 def designperm(order,kind):
  idx=np.asarray(order)[row]
  T,RH,ps=c[idx].T
  if kind=='physical':X=proxy[np.arange(len(g)),idx,None]
  elif kind=='air_contrast':X=air[np.arange(len(g)),idx,None]
  elif kind=='thermal':X=np.c_[low*z(T),low*z(RH)]
  return Q@X
 def stat(X,y):
  b=np.linalg.lstsq(X,y,rcond=None)[0];r=y-X@b
  return b, (y@y-r@r)/(y@y)
 n=len(forests);orders=[np.arange(n)]+[rng.permutation(n) for _ in range(1999)]
 within_orders=[np.arange(n)]
 for j in range(1999):
  order=np.arange(n)
  for region in sorted(set(regions[f] for f in forests)):
   ix=np.array([i for i,f in enumerate(forests) if regions[f]==region]);order[ix]=rng.permutation(ix)
  within_orders.append(order)
 for kind in ['physical','air_contrast','thermal']:
  Y=Q@g.y.values;X=designperm(orders[0],kind)
  if Q.shape[0]<=X.shape[1] or np.linalg.matrix_rank(X)<X.shape[1]:continue
  b,r2=stat(X,Y)
  # Test whole model gain, conditional on species and panels. Permute site climates.
  p=(sum(stat(designperm(o,kind),Y)[1]>=r2-1e-10 for o in orders))/len(orders)
  q=(sum(stat(designperm(o,kind),Y)[1]>=r2-1e-10 for o in within_orders))/len(within_orders)
  mods.append([label,kind,n,g.taxon_key.nunique(),len(g),Q.shape[0],b[0],b[1] if len(b)>1 else np.nan,r2,p,q])
 # Region holdout, fixed trait coefficients, within-panel centered ranks and forest weights.
 g['region']=g.landscape_id.map(regions)
 T=g.landscape_id.map(cl.temperature);RH=g.landscape_id.map(cl.rh);ps=g.landscape_id.map(cl.pressure)
 g['physics']=metric(T.values,RH.values,ps.values)
 for reg in sorted(g.region.unique()):
  h=g[g.region!=reg];v=g[g.region==reg]
  for name,terms in [('peak_mass',['peak','mass']),('peak_mass_physical',['peak','mass','physics'])]:
   X,V=scale(h,v,terms);transfer.append([label,reg,name,loss(h,X,v,V)])
pd.DataFrame(mods,columns=['sample','model','forests','species','rows','residual_contrasts','b1','b2','partial_r2','p_all','p_within_region']).to_csv(OUT/'climate_tests.csv',index=False)
pd.DataFrame(transfer,columns=['sample','held_region','model','mse']).to_csv(OUT/'climate_holdout.csv',index=False)
