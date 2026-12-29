"""Independent sensitivity, NOT the reviewer's unnamed phylogenetic test.
Forest fixed effects, tip phylogenetic & species-specific random effects, REML,
two-sided approximate t test. Repeat on first 10 actual PHYLACINE trees."""
from pathlib import Path
import re,sys,hashlib,numpy as np,pandas as pd
from zipfile import ZipFile
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.stats import t
P=Path(__file__).resolve().parent.parent/'forest31_3dsdm_v1'
M=pd.read_csv(P/'outputs/oracle_external_diet_membership.csv.gz')
keys=pd.read_csv(P/'inputs/range_species_keys.csv').set_index('bat_key')
raw=Path(sys.argv[1]);assert hashlib.sha256(raw.read_bytes()).hexdigest()==pd.read_csv(P/'inputs/climate_source_receipts.csv').query("file=='PHYLACINE_1.2.1.zip'").sha256.iloc[0]
Z=ZipFile(raw)
def trees():
 trans={}
 with Z.open('Data/Phylogenies/Complete_phylogeny.nex') as f:
  for l in f:
   x=l.decode('ascii','replace').strip()
   m=re.fullmatch(r'(\d+)\s+([^,;\s]+)[,;]?',x)
   if m:trans[m.group(1)]=m.group(2)
   if x.startswith('TREE '):yield trans,x.split('[&R]',1)[1].strip()
def tree_cov(nw,lookup,labels):
 toks=re.findall(r'[(),:;]|[^(),:;\s]+',nw);i=0;par=[];length=[];tips={}
 def parse(parent):
  nonlocal i
  me=len(par);par.append(parent);length.append(0.)
  if toks[i]=='(':
   i+=1
   while True:
    parse(me)
    if toks[i]==',':i+=1;continue
    assert toks[i]==')';i+=1;break
   if toks[i] not in [',',')',':',';']:i+=1
  else:
   nm=toks[i];i+=1
   if nm in lookup:tips[lookup[nm]]=me
  if toks[i]==':':i+=1;length[me]=float(toks[i]);i+=1
  return me
 parse(-1)
 assert set(labels)<=set(tips)
 depth=np.zeros(len(par))
 for j in range(1,len(par)):depth[j]=depth[par[j]]+length[j]
 paths=[]
 for l in labels:
  k=tips[l];s=set()
  while k>=0:s.add(k);k=par[k]
  paths.append(s)
 K=np.array([[max(depth[list(a&b)]) for b in paths] for a in paths]);diag=np.sqrt(np.diag(K));K=K/np.outer(diag,diag)
 return K
def gls(q,K,S):
 y=q.upper_share.to_numpy();F=pd.get_dummies(q.forest,dtype=float).to_numpy();X=np.column_stack([F,q.oracle_external_diet]);n,p=X.shape
 # profile restricted likelihood for sigma2, species intercept nugget control + evolutionary K
 def fit(lr,ret=False):
  V=np.eye(n)+np.exp(lr[0])*K+np.exp(lr[1])*S
  fac=cho_factor(V,check_finite=False);vX=cho_solve(fac,X,check_finite=False);vy=cho_solve(fac,y,check_finite=False);H=X.T@vX
  b=np.linalg.solve(H,X.T@vy);res=y-X@b;Q=res@cho_solve(fac,res,check_finite=False);s2=Q/(n-p)
  score=(n-p)*np.log(s2)+2*np.log(np.diag(fac[0])).sum()+np.linalg.slogdet(H)[1]
  if ret:
   se=np.sqrt(s2*np.linalg.inv(H)[-1,-1]);return b[-1],se,2*t.sf(abs(b[-1]/se),n-p),np.exp(lr)
  return score
 r=minimize(fit,[-1,-1],bounds=[(-12,7),(-12,7)],method='L-BFGS-B')
 return fit(r.x,True)
rows=[]
for j,(lookup,nw) in enumerate(trees()):
 if j>=10:break
 for mode,cohort in [('dual','joint'),('stature','mass_only')]:
  q=M[(M['mode']==mode)&(M.cohort==cohort)&(M.panel=='presence_union_15km')].copy()
  q=q[q.groupby('forest').forest.transform('size').gt(1)]
  bats=sorted(q.bat_key.unique());names=keys.loc[bats,'phylacine_name'].tolist();C=tree_cov(nw,lookup,names)
  ind=np.searchsorted(bats,q.bat_key);K=C[np.ix_(ind,ind)];S=(ind[:,None]==ind[None,:]).astype(float)
  b,se,p,ratio=gls(q,K,S);print(j+1,mode,cohort,'beta',b,'SE',se,'P',p,'phylo/species variance ratios',ratio,flush=True);rows.append(dict(tree=j+1,mode=mode,cohort=cohort,beta=b,se=se,p=p,phylo_variance_ratio=ratio[0],species_variance_ratio=ratio[1]))

pd.DataFrame(rows).to_csv(Path(__file__).resolve().parent/'outputs/phylogenetic_gls.csv',index=False)
