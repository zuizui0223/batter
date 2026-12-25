"""Exploratory pair separation and shared dietary competitor load, DB v1.2."""
from pathlib import Path
import sys
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
from v12_sensitivity import *
OUT=Path(__file__).resolve().parent
from scipy.linalg import qr
from scipy.stats import t as td
rng=np.random.default_rng(20261225)
d=dedup(a)
d=d[d.share & d.q.notna() & (d.records>0)].copy()
d['peak']=-np.log(d.peak_frequency_khz)
d['dur']=np.log(d.call_duration_ms)
# Diet composition: distinguish broad plant from animal, and split plant where internally consistent.
d['otherplant']=d.diet_plant_pct-d.diet_fruit_pct-d.diet_nectar_pct
diet3=['diet_invertebrate_pct','diet_vertebrate_pct','diet_plant_pct']
diet5=['diet_invertebrate_pct','diet_vertebrate_pct','diet_fruit_pct','diet_nectar_pct','otherplant']
def eligible(g,cols):
 v=g[cols]
 return g[v.notna().all(axis=1)&(v.min(axis=1)>=-1)&((v.sum(axis=1)-100).abs()<=1)].copy()
def matrix(g,cols):
 p=g[cols].clip(lower=0).values
 p=p/p.sum(axis=1,keepdims=True)
 return np.minimum(p[:,None,:],p[None,:,:]).sum(axis=2)
def pairs(g,cols,kind):
 rows=[]
 for panel,h in g.groupby('panel_id'):
  h=h.sort_values('taxon_key').reset_index(drop=True)
  if len(h)<3:continue
  U=matrix(h,cols) if kind!='tree' else 1-np.abs(h.tree_fruit_share.values[:,None]-h.tree_fruit_share.values[None,:])
  if kind=='tree':
   # Share is recorded on 0–1 scale (assert below).
   assert (U>=-1e-8).all() and (U<=1+1e-8).all()
  S=h.taxon_key.tolist()
  K=cov_of(S)
  ranks=(h.q.rank()-1)/(len(h)-1)
  for i,j in zip(*np.triu_indices(len(h),1)):
   other=np.ones(len(h),bool);other[[i,j]]=False
   # Competitors are all other detected taxa with dietary overlap; omit focal taxa.
   common=np.minimum(U[i,other],U[j,other])
   x,y=h.iloc[i],h.iloc[j]
   rows.append([x.landscape_id,panel,S[i],S[j],abs(x.q-y.q),abs(ranks[i]-ranks[j]),U[i,j],common.sum(),common.mean(),len(h),min(x.records,y.records),abs(x.lr-y.lr),abs(x.mass-y.mass),abs(x.peak-y.peak),np.sqrt(max(0,K[i,i]+K[j,j]-2*K[i,j])),int(x.guild==y.guild)])
 return pd.DataFrame(rows,columns=['forest','panel','sp1','sp2','gap','rankgap','overlap','load','meanload','richness','minrecords','bone','mass','peak','phylo','guild_same']).assign(pair=lambda h:h.sp1+'|'+h.sp2)
# Fixed effect projection using rank-revealing QR; forest equal weights, panel equal within forest.
def residualize(h,cols,fe):
 count=h.groupby('panel').gap.transform('size')
 npan=h[['forest','panel']].drop_duplicates().forest.value_counts()
 w=(count*h.forest.map(npan))**-.5
 X=np.column_stack([h[c].values for c in cols]) if cols else np.empty((len(h),0))
 F=[pd.get_dummies(h[c],dtype=float).values for c in fe if c!='species']
 if 'species' in fe:
  species=sorted(set(h.sp1)|set(h.sp2))
  S=np.zeros((len(h),len(species)));I=pd.Index(species)
  S[np.arange(len(h)),I.get_indexer(h.sp1)]=1;S[np.arange(len(h)),I.get_indexer(h.sp2)]=1;F.append(S)
 X=np.c_[X,*F] if F else X
 A=X*w.values[:,None]
 if A.shape[1]:
  Q,R,p=qr(A,mode='economic',pivoting=True)
  rank=np.sum(np.abs(np.diag(R))>1e-9*max(1,np.abs(R[0,0])))
  Q=Q[:,:rank]
 else:Q=np.empty((len(h),0));rank=0
 def res(x):
  v=x*w.values;return v-Q@(Q.T@v)
 return res,w,rank
def fit(h,outcome,x,controls,fe):
 h=h.dropna(subset=[outcome,x,*controls]).reset_index(drop=True)
 if len(h)<20 or h.forest.nunique()<4:return None
 res,w,nuis=residualize(h,controls,fe)
 Y=res(h[outcome].values);X=res(h[x].values);xx=X@X
 if xx<1e-10 or len(Y)-nuis<3:return None
 b=(X@Y)/xx;err=Y-X*b
 k=pd.factorize(h.forest)[0];G=k.max()+1
 # Forest-cluster CR1 uncertainty; does not model cross-forest residual dependence of shared species.
 scores=np.bincount(k,X*err);se=np.sqrt(G/(G-1)*scores@scores)/xx
 ci=td.ppf(.975,G-1)*se
 # Restricted wild forest cluster score bootstrap, preserves entire panel/pair blocks within forest.
 z=np.bincount(k,X*Y)
 obs=abs(z.sum())
 null=np.abs(rng.choice([-1,1],size=(9999,G))@z)
 p=(1+(null>=obs-1e-12).sum())/10000
 return [len(h),G,h.panel.nunique(),h.pair.nunique(),len(set(h.sp1)|set(h.sp2)),b,b-ci,b+ci,p,xx,(b*b*xx)/(Y@Y)]
samples={}
cap=d[(d.method=='capture')&~d.hdc]
samples['capture_broad']=(eligible(cap,diet3),diet3,'diet')
samples['phyllo_fine']=(eligible(cap[cap.fam=='Phyllostomidae'],diet5),diet5,'diet')
fr=cap[(cap.fam=='Phyllostomidae')&(cap.diet_fruit_pct>=70)&(cap.tree_fruit_records>=5)&cap.tree_fruit_share.notna()]
samples['fruit_tree']=(fr,diet5,'tree')
audio=eligible(d[(d.method=='acoustic')&~d.hdc],diet3)
samples['acoustic_broad']=(audio,diet3,'diet')
results=[];coverage=[];desc=[];pall=[]
for label,(g,cols,kind) in samples.items():
 print(label,len(g),g.taxon_key.nunique(),g.landscape_id.nunique(),flush=True)
 for rec in [1,5,10]:
  # Build load from detected taxa at the cutoff, not from outcome-complete focal dyads.
  h=pairs(g[g.records>=rec],cols,kind)
  if h.empty:continue
  coverage.append([label,rec,len(h),h.forest.nunique(),h.pair.nunique(),h.overlap.std(),h.load.std()])
  if rec==1:pall.append(h.assign(sample=label))
  high=h.overlap>=.8; low=h.overlap<=.2
  for tag,mask in [('high',high),('low',low)]:
   v=h[mask];desc.append([label,rec,tag,len(v),v.forest.nunique(),v.groupby('forest').gap.mean().mean()])
  # Static prediction: high diet similarity -> greater vertical distance. Control panel and additive species identity.
  for resp in ['gap','rankgap']:
   for mdl,ctl,fe in [('panel',[],['panel']),('traits',['bone','mass','phylo'],['panel']),('species_traits',['bone','mass','phylo'],['panel','species'])]:
    if label=='acoustic_broad' and mdl!='panel':ctl=ctl+['peak']
    r=fit(h,resp,'overlap',ctl,fe)
    if r:results.append([label,rec,'static',resp,mdl,'overlap',*r])
  # Within the same pair across forests: common dietary competitor load at fixed panel, pair.
  h=h[h.groupby('pair').forest.transform('nunique')>=2].copy()
  for resp in ['gap','rankgap']:
   for x in ['load','meanload']:
    r=fit(h,resp,x,[],['panel','pair'])
    if r:results.append([label,rec,'repeated_pair',resp,'pair_panel',x,*r])
pd.DataFrame(results,columns=['sample','minrecords','test','outcome','model','term','rows','forests','panels','pairs','species','beta','lo','hi','p_wild','x_variance','partial_r2']).to_csv(OUT/'effects.csv',index=False)
pd.DataFrame(coverage,columns=['sample','minrecords','rows','forests','pairs','sd_overlap','sd_load']).to_csv(OUT/'coverage.csv',index=False)
pd.DataFrame(desc,columns=['sample','minrecords','overlap_group','rows','forests','forest_mean_gap']).to_csv(OUT/'descriptive.csv',index=False)
pd.concat(pall).to_csv(OUT/'pairs.csv.gz',index=False,compression={'method':'gzip','mtime':0})
