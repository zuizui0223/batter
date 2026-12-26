"""Exploratory matched-sample and taxonomic transfer tests on PR114 and DB v1.2."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr,rankdata
from scipy.linalg import null_space
import itertools
O=Path(__file__).resolve().parent; R=O.parents[1];DB=R/'database/tables'
def read(x):return pd.read_csv(DB/(x+'.csv.gz'))
T=read('traits').set_index('accepted_key')
B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
S=read('species').set_index('accepted_key')
nr=pd.read_csv(O.parent/'voice_open_v1/results/no_recorder_rows.csv')
nr=nr.join(T[['diet_invertebrate_pct','foraging_group']],on='key')
nr=nr[nr.diet_invertebrate_pct>=90].copy()
nr['primary']=nr.peak
nr['other']=nr.finger
nr['realm']=nr.region.map(lambda x:'Australia' if x=='Kimberley' else 'Africa' if x=='Pafuri' else 'Neotropics')
nr['genus']=nr.key.str.split('_').str[0]
a=read('forest_species')
a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012')].copy()
a=a[(a.method=='capture')&a.value_kind.str.startswith('share')]
a=a.join(T,on='accepted_key')
a=a[a.accepted_key.map(S.family)=='Phyllostomidae'].copy()
a['finger']=np.log(a.digit3_over_digit5.where(a.accepted_key.map(B)=='used in the synthesis'))
a['peak']=-np.log(a.peak_frequency_khz);a['mass']=np.log(a.mass_g);a['wl']=np.log(a.wing_loading_N_m2);a['ar']=np.log(a.aspect_ratio)
a['family']='Phyllostomidae'
# One value per species and forest; avoid treating repeated surveys as independent forests.
ph=a.groupby(['landscape_id','accepted_key']).agg(y=('upper_share','mean'),n=('records','sum'),finger=('finger','first'),peak=('peak','first'),mass=('mass','first'),wl=('wl','first'),ar=('ar','first'),family=('family','first'),foraging_group=('foraging_group','first')).reset_index().rename(columns={'landscape_id':'region','accepted_key':'key'})
ph['primary']=ph.finger;ph['other']=ph.peak;ph['genus']=ph.key.str.split('_').str[0]
# No response used to select region inclusion except nonconstant y (constant ranks can't test ordering).
def prep(d,terms,minn=4):
 g=d.dropna(subset=['y']+terms).copy()
 g=g[g.groupby('region').key.transform('size')>=minn].reset_index(drop=True)
 return g
def rankvec(x):
 return (rankdata(x)-1)/(len(x)-1)-.5
def rmat(d,terms,cat=None):
 # Within-region ranks on the matched set, equal weighting by region.
 Y=d.groupby('region').y.transform(rankvec).values
 X=np.column_stack([d.groupby('region')[c].transform(rankvec).values for c in terms]) if terms else np.empty((len(d),0))
 if cat is not None:
  A=np.column_stack([(d[cat]==k).astype(float) for k in levels[cat]]) if levels[cat] else np.empty((len(d),0))
  A=A-pd.DataFrame(A).groupby(d.region.reset_index(drop=True)).transform('mean').values
  X=np.c_[X,A]
 return X,Y
def fit(h,terms,cat=None):
 X,Y=rmat(h,terms,cat); w=1/np.sqrt(h.groupby('region').key.transform('size').values)
 return np.linalg.lstsq(X*w[:,None],Y*w,rcond=1e-9)[0]
def score(v,terms,b,cat=None):
 X,Y=rmat(v,terms,cat);pred=X@b
 losses=(Y-pred)**2
 rows=[]
 for reg,i in v.groupby('region').indices.items():
  u=Y[i];p=pred[i];rho=spearmanr(u,p).statistic if np.ptp(p)>1e-9 and np.ptp(u)>0 else np.nan
  ii,jj=np.triu_indices(len(u),1);dy=u[ii]-u[jj];dp=p[ii]-p[jj];use=dy!=0
  chance=np.where(np.abs(dp)<1e-10,.5,(np.sign(dp)==np.sign(dy)).astype(float))
  rows.append([reg,len(i),float(losses[i].mean()),rho,chance[use].mean() if use.any() else np.nan,int(use.sum())])
 return rows
sets=[('insect_core',nr,['peak','mass'],'peak'),('insect_matched_wing',nr,['peak','mass','wl'],'peak'),('insect_matched_bone',nr,['peak','mass','finger'],'peak'),('phyllo_core',ph,['finger','mass'],'finger'),('phyllo_matched_sound',ph,['finger','peak','mass'],'finger'),('phyllo_fruit',ph[ph.foraging_group=='fruit'],['finger','mass'],'finger')]
rows=[];coverage=[];within=[]
for lab,d,terms,primary in sets:
 for min_n in [4,3]:
  g=prep(d,terms,min_n);coverage.append([lab,min_n,len(g),g.region.nunique(),g.key.nunique(),g.genus.nunique(),g.family.nunique()])
  if g.region.nunique()<2:continue
  # Main strict comparisons use matched samples and region-centered feature ranks.
  c='family' if lab.startswith('insect') else 'foraging_group'
  levels={c:sorted(g[c].dropna().unique())}
  models=[('no_traits',[],None),('mass',['mass'],None),(primary,[primary],None),(primary+'+mass',[primary,'mass'],None),('all',terms,None),('context+mass',['mass'],c),('context+mass+'+primary,['mass',primary],c)]
  if len(terms)>2:
   others=[x for x in terms if x!=primary];models.append(('all_except_'+primary,others,None))
  # All regions are held one at a time. For unseen species/genus purge overlapping taxa from training.
  for mode in ['region','region_species','region_genus']+(['realm'] if lab.startswith('insect') else []):
   block='realm' if mode=='realm' else 'region'
   for held in sorted(g[block].unique()):
    v=g[g[block]==held].reset_index(drop=True);h=g[g[block]!=held].copy()
    if mode=='region_species':h=h[~h.key.isin(v.key)]
    if mode=='region_genus':h=h[~h.genus.isin(v.genus)]
    h=prep(h,terms,min_n)
    if h.region.nunique()<2:
     rows.append([lab,min_n,mode,held,'not_estimable','',len(h),h.region.nunique(),h.key.nunique(),len(v),np.nan,np.nan,np.nan,0]);continue
    for name,ts,cat in models:
     # For unknown categorical labels, no informed extrapolation; coefficients from training, new labels get zero (minimum norm).
     b=fit(h,ts,cat)
     for reg,n,mse,rho,acc,npair in score(v,ts,b,cat):
      rows.append([lab,min_n,mode,held,name,reg,len(h),h.region.nunique(),h.key.nunique(),n,mse,rho,acc,npair])
  # Within-category partial effect with mass: ranks from same region; residualize region×family or genus.
  # Same group contrasts isolate interspecific variation; report number of contributing groups and taxa.
  for cat in ['family','genus']:
   h=g.copy();h['block']=h.region+'|'+h[cat].astype(str)
   h=h[h.groupby('block').key.transform('size')>=2].copy().reset_index(drop=True)
   if h.region.nunique()<2:continue
   X,Y=rmat(g,[primary,'mass'])
   xx=pd.DataFrame(X,index=g.index,columns=['x','m']);xx['y']=Y
   k=g.assign(block=g.region+'|'+g[cat].astype(str))
   ix=k[k.groupby('block').key.transform('size')>=2].index
   w=1/np.sqrt(k.loc[ix].groupby('region').key.transform('size').values)
   q=xx.loc[ix].groupby(k.loc[ix,'block']).transform(lambda z:z-z.mean()).values*w[:,None]
   if np.linalg.matrix_rank(q[:,:2])<2:continue
   b=np.linalg.lstsq(q[:,:2],q[:,2],rcond=None)[0]
   x=q[:,0]-q[:,1]*(q[:,1]@q[:,0])/(q[:,1]@q[:,1]);y=q[:,2]-q[:,1]*(q[:,1]@q[:,2])/(q[:,1]@q[:,1])
   rg=pd.factorize(k.loc[ix,'region'])[0];G=rg.max()+1
   z=np.bincount(rg,x*y);obs=abs(z.sum());rng=np.random.default_rng(1234)
   signs=np.array(list(itertools.product([-1,1],repeat=G))) if G<=15 else rng.choice([-1,1],size=(9999,G))
   exceed=(np.abs(signs@z)>=obs-1e-12).sum()
   p=exceed/len(signs) if G<=15 else (1+exceed)/(len(signs)+1)
   within.append([lab,min_n,cat,G,len(ix),k.loc[ix,'key'].nunique(),k.loc[ix,'block'].nunique(),b[0],b[1],p,float(np.corrcoef(x,y)[0,1])])
pd.DataFrame(rows,columns=['sample','min_species','holdout','held','model','test_region','train_rows','train_regions','train_species','test_rows','mse','rho','pair_accuracy','n_pairs']).to_csv(O/'holdout.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(coverage,columns=['sample','min_species','rows','regions','species','genera','families']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(within,columns=['sample','min_species','within','regions','rows','species','blocks','beta_primary','beta_mass','p_sign','partial_r']).to_csv(O/'within_taxonomy.csv',index=False)
# Summaries of matched holdouts: same regions across every model within each sample/fold rule.
h=pd.read_csv(O/'holdout.csv.gz');h=h[h.model!='not_estimable']
h.groupby(['sample','min_species','holdout','model']).agg(folds=('test_region','size'),mse=('mse','mean'),rho=('rho','mean'),pair_accuracy=('pair_accuracy','mean')).reset_index().to_csv(O/'summary.csv',index=False)

# Direction of trait-only comparisons within taxa versus between taxa; observed pairs descriptive.
D=[]
for lab,d,terms,primary in sets:
 g=prep(d,terms,4)
 for reg,h in g.groupby('region'):
  i,j=np.triu_indices(len(h),1);y=h.y.values[i]-h.y.values[j]
  for cat in ['family','genus']:
   same=h[cat].values[i]==h[cat].values[j]
   for group,sub in [('within',same),('between',~same)]:
    for trait in [primary,'mass']:
     x=h[trait].values[i]-h[trait].values[j];mask=sub&(np.abs(y)>1e-12)
     if mask.any():
      acc=np.where(np.abs(x)<1e-12,.5,(np.sign(x)==np.sign(y)).astype(float))
      D.append([lab,reg,cat,group,trait,int(mask.sum()),acc[mask].mean()])
pd.DataFrame(D,columns=['sample','region','taxon','group','trait','n_pairs','accuracy']).to_csv(O/'pair_taxonomy.csv',index=False)
