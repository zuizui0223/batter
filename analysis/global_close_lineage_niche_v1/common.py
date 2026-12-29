from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import cholesky,solve_triangular
import networkx as nx
import itertools
OUT=Path('outputs'); OUT.mkdir(exist_ok=True)
def sibling(repo,local):return Path('../'+repo) if Path('../'+repo).exists() else Path('../'+local)
BASE=sibling('global_functional_niche_atlas_v1','global_macro')
FINE=sibling('global_fine_trophic_niche_v1','global_fine')
RES=sibling('global_resource_niche_v1','global_resource')
VERT=sibling('global_observed_niche_bridge_v1','global_vertical')
EXT=sibling('global_resource_extension_africa_v1','global_extension')
M=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz',low_memory=False).set_index('accepted_key')
TREE=np.load(BASE/'outputs/phylo_cor.npz')
TI=pd.Index(TREE['accepted_key']); K=TREE['cor']
CL=[f'bio{i}_q50' for i in [1,4,12,15]]
CW=[f'bio{i}_width' for i in [1,4,12,15]]
D=[f'diet_{x}_pct' for x in ['invertebrate','vert_endo','vert_ecto','fish','vert_unknown','scavenge','fruit','nectar','seed','plantother']]
T=['DIII','DV','peak']
for col,src in [('mass','mass_g'),('forearm','forearm_mm'),('DIII','digit3_mm'),('DV','digit5_mm'),('peak','peak_frequency_khz'),('bandwidth','call_bandwidth_khz'),('duration','call_duration_ms')]:
 M[col]=np.log(M[src].where(M[src]>0))
guild=M[D].fillna(-1).idxmax(axis=1).str.replace('diet_','').str.replace('_pct','')
M['guild']=guild.where(M[D].max(axis=1).ge(70),'mixed')
M['exact_diet']=M[D].fillna(-1).astype(str).agg('|'.join,axis=1)
M['gg']=M.family+'|'+M.genus+'|'+M.guild
M['fg']=M.family+'|'+M.guild
M['gg_exact']=M.gg+'|'+M.exact_diet
M['gg_mode']=M.gg+'|'+M.foraging_group.fillna('UNKNOWN')
M['gg_realm']=M.gg+'|'+M.realm.fillna('UNKNOWN')
COMMON=M[M.complete_climate_diet & M.index.isin(TI)].dropna(subset=['mass']+T+CL+CW+D).copy().sort_index()
Q=COMMON[COMMON.guild.ne('mixed')].copy()
VP=pd.read_csv(VERT/'outputs/vertical_profiles.csv.gz')
FP=pd.read_csv(FINE/'outputs/profiles.csv.gz')
# Fricke positive-original profile from #177, reconstruct from same pinned raw/source code if pickle absent.
fpfile=VERT/'inputs/food_profiles.pkl'
if fpfile.exists():
 fp=pd.read_pickle(fpfile)
 fp=fp[fp.food_panel.eq('plant_fricke_positive_family')]
else:
 # #177 build.py has its exact source gate; it reconstructs this pickle from pinned #176 original network.
 raise FileNotFoundError('Run #177 build.py first to materialize original food profiles')
P={}; PCs={}; TYPE={}
for ds,dom,r in FP[['dataset','domain','resolution']].drop_duplicates().itertuples(index=False,name=None):
 p=FP[(FP.dataset==ds)&(FP.domain==dom)&(FP.resolution==r)].pivot(index='accepted_key',columns='prey_label',values='study_equal_weight_share').fillna(0)
 P[ds+'_'+dom+'_'+r]=p
 TYPE[ds+'_'+dom+'_'+r]='invertebrate' if dom=='arthropod' else 'fruit'
P['fricke_positive_plant_family']=fp.pivot(index='accepted_key',columns='prey_label',values='study_equal_weight_share').fillna(0)
TYPE['fricke_positive_plant_family']='fruit'
# AfroBaT incidence normalized, not independent of Batbase.
a=pd.read_csv(EXT/'outputs/afrobat_order_profiles.csv.gz')
for gate,g in a.groupby('gate'):
 p=g.pivot(index='bat',columns='order',values='incidence_share').fillna(0)
 P['afrobat_'+gate]=p;TYPE['afrobat_'+gate]='invertebrate'
for lab,p in P.items():
 assert p.index.is_unique and np.allclose(p.sum(axis=1),1),lab
 p=np.sqrt(p)
 P[lab]=p
 xx=p-p.mean(0);u,s,_=np.linalg.svd(xx.to_numpy(),full_matrices=False)
 PCs[lab]=pd.DataFrame(u[:,:3]*s[:3],index=p.index,columns=['foodPC1','foodPC2','foodPC3'])
FPC=['foodPC1','foodPC2','foodPC3']
def z(a):
 a=np.asarray(a,float); sd=np.std(a,axis=0)
 return (a-a.mean(0))/np.where(sd>1e-12,sd,1)
def residual(x,a):
 return a-x@np.linalg.lstsq(x,a,rcond=None)[0] if x.shape[1] else a.copy()
def ss(x,y):
 e=residual(x,y)
 return np.sum(e*e),np.linalg.matrix_rank(x) if x.shape[1] else 0
def ksub(ix,lam):
 i=TI.get_indexer(ix);assert min(i)>=0
 return (1-lam)*np.eye(len(i))+lam*K[np.ix_(i,i)]
def norm_tree(ii,jj):
 return float(2*(1-K[TI.get_loc(ii),TI.get_loc(jj)]))
def groups(q,g):
 return q[q[g].map(q[g].value_counts())>=2]
def hell(a,b):
 return np.linalg.norm(a-b)/np.sqrt(2)
def cohort_summary(q):
 return dict(species=len(q),genera=q.genus.nunique(),families=q.family.nunique(),guilds=q.guild.nunique(),realms=q.realm.nunique(),insect=int(q.guild.eq('invertebrate').sum()),fruit=int(q.guild.eq('fruit').sum()))
def fit(Z,X,Y,eff_n=None,min_df=8,cluster=None,perm=False,seed=28):
 Y=np.asarray(Y,float);Y=Y[:,None] if Y.ndim==1 else Y
 nr=len(Y) if eff_n is None else eff_n
 e0,r0=ss(Z,Y);A=np.column_stack((Z,X));e,r=ss(A,Y)
 result=dict(rank=r,base_rank=r0,df=nr-r,base_ss=e0,full_ss=e)
 if r-r0!=X.shape[1]:return dict(result,status='trait_rank_failure'),None
 if nr-r<min_df:return dict(result,status='insufficient_df'),None
 if e0<=1e-10:return dict(result,status='invariant_response'),None
 # conditioning computed on base-adjusted standardized columns
 xr=residual(Z,X)
 sd=np.sqrt(np.sum(xr*xr,axis=0))
 G=xr/sd
 result.update(status='ok',partial_all=1-e/e0,adjusted_all=1-(e/(nr-r))/(e0/(nr-r0)),condition=float(np.linalg.cond(G)),corr_DIII_DV=float(G[:,0]@G[:,1]))
 result['vif_max']=float(np.linalg.inv(G.T@G).diagonal().max())
 B=np.linalg.lstsq(A,Y,rcond=None)[0][-X.shape[1]:]
 for i,t in enumerate(T):
  R=np.column_stack((Z,np.delete(X,i,axis=1)));er,rr=ss(R,Y)
  result['partial_'+t]=1-e/er if er>1e-10 else np.nan
  result['adjusted_'+t]=1-(e/(nr-r))/(er/(nr-rr)) if er>1e-10 else np.nan
  if Y.shape[1]==1:result['beta_'+t]=float(B[i,0])
  # wild-cluster sign residual diagnostic, fit projection of each draw; observational approximation only.
  if perm and cluster is not None and er>1e-10:
   unique,ici=np.unique(cluster,return_inverse=True)
   if len(unique)>=5:
    rng=np.random.default_rng(seed+i);nperm=499
    W=rng.choice([-1.,1.],(len(unique),nperm));E=residual(R,Y)
    f=np.einsum('ij,ik->ijk',E,W[ici]).reshape(len(Y),-1)
    # Reduced residual randomization: Yhat_R annihilated by both designs.
    Rf=residual(R,f).reshape(len(Y),Y.shape[1],nperm)
    Af=residual(A,f).reshape(len(Y),Y.shape[1],nperm)
    erp=(Rf*Rf).sum(axis=(0,1));ep=(Af*Af).sum(axis=(0,1));rp=1-ep/np.maximum(erp,1e-15)
    result['wild_p_'+t]=(1+(rp>=result['partial_'+t]-1e-12).sum())/(nperm+1)
 return result,B

def match_pairs(q,g='gg',fine=None,max_food=None,coarse_max=None,shared_realm=False,one=False,eligible=None):
 # max-cardinality minimum total tree distance. One per genus variant chooses closest allowed pair.
 edges=[]
 coarse=np.sqrt(q[D]/100)
 for gg,h in q.groupby(g):
  for a,b in itertools.combinations(sorted(h.index),2):
   if eligible is not None and (a,b) not in eligible:continue
   c=hell(coarse.loc[a],coarse.loc[b])
   if coarse_max is not None and c>coarse_max:continue
   if shared_realm and not (set(str(h.loc[a,'realm']).split('|'))&set(str(h.loc[b,'realm']).split('|'))):continue
   f=hell(fine.loc[a],fine.loc[b]) if fine is not None else np.nan
   if max_food is not None and (not np.isfinite(f) or f>max_food):continue
   edges.append(dict(a=a,b=b,group=gg,genus=h.loc[a,'genus'],family=h.loc[a,'family'],guild=h.loc[a,'guild'],tree_dist=norm_tree(a,b),coarse_dist=c,fine_dist=f))
 if not edges:return pd.DataFrame(columns=['a','b','group','genus','family','guild','tree_dist','coarse_dist','fine_dist'])
 ed=pd.DataFrame(edges)
 if one:
  # at most one pair per genus, sorted deterministic.
  return ed.sort_values(['tree_dist','a','b']).drop_duplicates('genus').sort_values(['a','b']).reset_index(drop=True)
 G=nx.Graph()
 for j,r in ed.sort_values(['a','b']).reset_index(drop=True).iterrows():
  G.add_edge(r.a,r.b,weight=-r.tree_dist-1e-12*j)
 chosen={tuple(sorted(pair)) for pair in nx.max_weight_matching(G,maxcardinality=True)}
 return ed[[ (a,b) in chosen for a,b in zip(ed.a,ed.b)]].sort_values(['a','b']).reset_index(drop=True)
