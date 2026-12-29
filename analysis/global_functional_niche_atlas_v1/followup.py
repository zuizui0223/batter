from pathlib import Path
import re,itertools
import pandas as pd,numpy as np
from scipy.stats import rankdata,spearmanr
from scipy.linalg import cholesky,solve_triangular
O=Path(__file__).resolve().parent/'outputs';I=O.parent/'inputs'
d=pd.read_csv(O/'global_species_matrix.csv.gz',low_memory=False)
C=[f'bio{v}_{w}' for v in [1,4,12,15] for w in ['q50','width']]
D=['diet_invertebrate_pct','diet_vert_endo_pct','diet_vert_ecto_pct','diet_fish_pct','diet_vert_unknown_pct','diet_scavenge_pct','diet_fruit_pct','diet_nectar_pct','diet_seed_pct','diet_plantother_pct']
Y=C+['diet_invertebrate_pct','diet_fruit_pct','diet_nectar_pct','diet_vertebrates_pct','diet_effective_categories']
t=np.load(O/'phylo_cor.npz'); ix={k:i for i,k in enumerate(t['accepted_key'])}; cor=t['cor']
def std(a):
 a=np.asarray(a,float);return (a-a.mean(0))/np.where(a.std(0)>1e-12,a.std(0),1)
def reg(q,y,method):
 if method in ['family','genus']:
  q=q[q.groupby(method).accepted_key.transform('size')>=2]
 if len(q)<25 or (method in ['family','genus'] and q[method].nunique()<5):return None
 z=std(np.log(q[['mass_g','digit3_mm','digit5_mm']].values)); a=std(rankdata(q[y]))
 if np.std(a)<1e-8:return None
 B=np.column_stack([np.ones(len(q)),z[:,0]])
 if method in ['family','genus']:B=np.column_stack([B,pd.get_dummies(q[method],drop_first=True,dtype=float)])
 X=z[:,1:]; n=len(q)
 if method.startswith('phylo'):
  aidx=[ix[k] for k in q.accepted_key];lam=float(method.split('_')[1]); L=cholesky(lam*cor[np.ix_(aidx,aidx)]+(1-lam+1e-8)*np.eye(n),lower=True)
  a=solve_triangular(L,a,lower=True);B=solve_triangular(L,B,lower=True);X=solve_triangular(L,X,lower=True)
 def res(M):return a-M@np.linalg.lstsq(M,a,rcond=None)[0]
 R=X-B@np.linalg.lstsq(B,X,rcond=None)[0]
 Z=np.column_stack([B,X]);rank=np.linalg.matrix_rank(Z)
 if rank<Z.shape[1] or n-rank<8:return None
 b=np.linalg.lstsq(Z,a,rcond=None)[0][-2:]; e=(res(Z)**2).sum();s=(res(B)**2).sum()
 if s<=1e-12:return None
 return dict(n=n,families=q.family.nunique(),genera=q.genus.nunique(),beta3=b[0],beta5=b[1],inc3=((res(np.column_stack([B,X[:,1]]))**2).sum()-e)/s,inc5=((res(np.column_stack([B,X[:,0]]))**2).sum()-e)/s,inc_joint=1-e/s,digit_partial_r=np.corrcoef(R.T)[0,1],condition=np.linalg.cond(R))
q=d[d.complete_climate_diet].dropna(subset=['mass_g','digit3_mm','digit5_mm']+Y)
rows=[]
for tag,z in [('all',q),('invertebrate70',q[q.diet_invertebrate_pct.ge(70)]),('fruit70',q[q.diet_fruit_pct.ge(70)]),('phyllostomidae',q[q.family.eq('Phyllostomidae')]),('other_families',q[q.family.ne('Phyllostomidae')])]:
 for y in Y:
  for method in ['mass','family','genus','phylo_0.5','phylo_1']:
   r=reg(z,y,method)
   if r:rows.append(dict(cohort=tag,niche=y,method=method,**r))
# Leave-family-out sensitivity on all species and temperature center, fixed post-hoc focal signal.
for f in sorted(q.family.unique()):
 r=reg(q[q.family.ne(f)],'bio1_q50','mass')
 if r:rows.append(dict(cohort='leave_family:'+f,niche='bio1_q50',method='mass',**r))
pd.DataFrame(rows).to_csv(O/'digit_conditional.csv',index=False)
# Fine diet identity comparison: source-study pairs, binomial-like labels only.
f=pd.read_csv(I/'food_links.csv.gz',low_memory=False)
f=f[f.accepted_key.isin(d.loc[d.complete_climate_diet,'accepted_key'])&f.study.notna()&f.food.notna()].copy()
f['food_label']=f.food.astype(str).str.strip().str.lower().str.replace(r'\s+',' ',regex=True)
f=f[f.food_label.str.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+')&~f.food_label.str.endswith((' sp',' spp',' indet',' unknown'))]
f['kind']=np.select([f.food_kind.str.startswith('plant',na=False),f.food_kind.str.contains('insect|arthropod|arachnid',case=False,na=False)],['plant','arthropod'],default='other')
f=f[f.kind.ne('other')]
q=d[d.complete_climate_diet].set_index('accepted_key')
c=pd.DataFrame(std(q[C]),index=q.index);t=np.sqrt(q[D]/100)
r=[]
for (src,study,kind),g in f.groupby(['source','study','kind']):
 sets=g.groupby('accepted_key').food_label.agg(lambda x:set(x));sets=sets[sets.map(len)>=5]
 if len(sets)<2:continue
 for a,b in itertools.combinations(sets.index,2):
  A,B=sets[a],sets[b];r.append(dict(source=src,study=study,kind=kind,key_a=a,key_b=b,labels_a=len(A),labels_b=len(B),shared=len(A&B),jaccard_distance=1-len(A&B)/len(A|B),broad_diet_hellinger=np.linalg.norm(t.loc[a]-t.loc[b])/np.sqrt(2),climate_distance=np.linalg.norm(c.loc[a]-c.loc[b]),same_genus=q.loc[a,'genus']==q.loc[b,'genus']))
r=pd.DataFrame(r);r.to_csv(O/'documented_food_pairs.csv.gz',index=False)
s=[]
for (src,study,kind),g in r.groupby(['source','study','kind']):
 ns=len(set(g.key_a)|set(g.key_b));r0=spearmanr(g.climate_distance,g.jaccard_distance).statistic if len(g)>=6 and ns>=4 and g.jaccard_distance.nunique()>1 else np.nan
 s.append(dict(source=src,study=study,kind=kind,pairs=len(g),species=ns,median_jaccard=g.jaccard_distance.median(),median_broad_diet=g.broad_diet_hellinger.median(),rho_climate=r0))
pd.DataFrame(s).to_csv(O/'documented_food_studies.csv',index=False)
print('PASS',len(rows),'digit conditional rows',len(r),'documented pair rows',len(s),'source-study-kind')
# Sensitivity to duplicate compilations: choose richest source representation per normalized
# exact study name and kind before looking at diet distance. Spelling variants may still duplicate.
s=pd.DataFrame(s)
s['study_norm']=s.study.str.lower().str.strip().str.replace(r'\s+',' ',regex=True)
u=s.sort_values(['species','pairs','source'],ascending=[False,False,True]).drop_duplicates(['study_norm','kind'])
u.to_csv(O/'documented_food_studies_dedup.csv',index=False)
k=r.merge(u[['source','study','kind']],on=['source','study','kind'],validate='m:1')
k.to_csv(O/'documented_food_pairs_dedup.csv.gz',index=False)
print('Dedup representation',len(u),'study groups',len(k),'pairs (not independent)',len(set(k.key_a)|set(k.key_b)),'species',int((k.broad_diet_hellinger==0).sum()),int(((k.broad_diet_hellinger==0)&(k.jaccard_distance>=.5)).sum()),flush=True)
