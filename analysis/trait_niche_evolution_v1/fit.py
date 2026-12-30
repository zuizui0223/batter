import numpy as np,pandas as pd
from scipy.linalg import solve_triangular,cholesky
from scipy.stats import rankdata,t,false_discovery_control
d=pd.read_csv('panel.csv',index_col=0)
from pathlib import Path
p=np.load('trees.npz' if Path('trees.npz').exists() else 'matched.npz');d=d.loc[p['keys']];assert np.array_equal(p['keys'],d.index)
trees=p['C'];TT='voice_low voice_long finger aspect loading mass'.split()
land='rain cold_winter season climate_breadth trees height lai'.split()
diet='beetles flies moths'.split()
panels={'global':(TT,land+['plant_share']),'insects':(TT,diet),'food':(TT,['food_height']),'capture':(TT,['capture']),'capture_extended':(['finger'],['capture']),'acoustic':(TT,['acoustic']),'canopy':(TT,['above']),'fruit_extended':(['finger'],['food_height']),'canopy_five':(TT,['above5']),'canopy_extended':(['voice_low','voice_long'],['above']),'vertical_land':(TT,land+['plant_share','capture']),'climate':(TT,land[:4]),'insect_extended':(['voice_low','finger'],diet)}
summary=[];marg=[];members=[];details=[];sens=[]
halves=np.geomspace(.001,1e4,64)
def corr(S):
 r=np.sqrt(np.diagonal(S,axis1=-2,axis2=-1))
 return S/r[...,None,:]/r[...,None]
def gls(L,V):
 Z=solve_triangular(L,V,lower=True,check_finite=False)
 B=Z[:,0:1];Y=Z[:,1:]
 Y=Y-B@(B.T@Y/(B.T@B))
 return Y.T@Y/len(Y)
def ac(k,n):return 2*k+2*k*(k+1)/(n-k-1)
def kernels(C):
 I=np.eye(len(C));h=C[0,0];B=C/h
 yield B
 yield I
 for f in np.arange(.05,1,.05):yield (1-f)*B+f*I
 for u in halves:
  a=2*np.log(2)/u
  yield np.exp(-a*(h-C))*np.expm1(-a*C)/np.expm1(-a*h)
def choice(dev,n,k):
 bm,ind=dev[:2]+ac(k,n)
 nug=dev[2:21].min()+ac(k+1,n)
 ou=dev[21:].min()+ac(k+1,n)
 a=np.array([bm,ind,nug,ou]);best=['BM','IID','BM_noise','OU'][a.argmin()]
 b=dev[21:];j=b.argmin();lo,hi=np.where(b<=b[j]+3.84146)[0][[0,-1]]
 return [best,bm-ou,min(bm,ind,nug)-ou,halves[j],halves[lo] if lo else np.nan,halves[hi] if hi<len(b)-1 else np.nan]
for label,(T,Y) in panels.items():
 q=d.dropna(subset=list(set(T+Y+['mass','realm'])));n=len(q)
 print(label,n,q.family.nunique(),q.index.str.split('_').str[0].nunique(),flush=True)
 members.extend([[label,k] for k in q.index])
 if n<10:continue
 R=T+Y
 X=q[R].values;X=(X-X.mean(0))/np.where(X.std(0)>0,X.std(0),1)
 V=np.c_[np.ones(n),X];idx=d.index.get_indexer(q.index)
 pairs=[(i,j) for i in range(len(T)) for j in range(len(T),len(R)) if q[R[j]].nunique()>=3]
 if not pairs:continue
 ii,jj=np.array(pairs).T
 raw=np.corrcoef(X.T);rho=np.corrcoef(rankdata(X,axis=0).T)
 for tree,A in enumerate(trees):
  C=A[np.ix_(idx,idx)]
  S=[];ld=[]
  for K in kernels(C):
   L=cholesky(K+1e-10*np.eye(n),lower=True,check_finite=False)
   S.append(gls(L,V));ld.append(2*np.log(L.diagonal()).sum())
  S=np.array(S);ld=np.array(ld)
  U=ld[:,None]+n*np.log(np.maximum(S.diagonal(axis1=1,axis2=2),1e-20))
  for j,v in enumerate(R):
   if q[v].nunique()>=3:marg.append([label,n,tree,v,*choice(U[:,j],n,2)])
  B=corr(S);D=U[:,ii]+U[:,jj]+n*np.log(np.maximum(1-B[:,ii,jj]**2,1e-16))
  for l,(i,j) in enumerate(pairs):
   best=21+D[21:,l].argmin()
   r=B[0,i,j];pr=2*t.sf(abs(r)*np.sqrt((n-2)/max(1-r*r,1e-14)),n-2)
   details.append([label,n,tree,R[i],R[j],rho[i,j],raw[i,j],r,pr,B[best,i,j],*choice(D[:,l],n,5)])
  for method,K in [('BM',C/C[0,0]),('half_noise',C/C[0,0]*.5+.5*np.eye(n))]:
   L=cholesky(K,lower=True)
   for mass in [True,False]:
    controls=np.c_[pd.get_dummies(q[['family','realm']],dtype=float).values,q.mass] if mass else pd.get_dummies(q[['family','realm']],dtype=float).values
    W=solve_triangular(L,controls,lower=True);Z=solve_triangular(L,X,lower=True)
    rank=np.linalg.matrix_rank(W)
    if n-rank<6:continue
    E=Z-W@np.linalg.lstsq(W,Z,rcond=None)[0]
    s=corr(E.T@E+np.eye(len(R))*1e-14)
    for i,j in pairs:
     if mass==(R[i]=='mass') or min(np.linalg.norm(E[:,i]),np.linalg.norm(E[:,j]))<1e-6:continue
     sens.append([label,tree,method,R[i],R[j],s[i,j],n-rank-1])
cols='winner AICc_BM_minus_OU OU_advantage half_Myr profile_lo profile_hi'
def save(data,header,name):
 a=pd.DataFrame(data,columns=header.split())
 a.to_csv(name+'.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 return a
m=save(marg,'panel n tree variable '+cols,'univariate')
r=save(details,'panel n tree trait niche spearman pearson BM_r BM_p OU_r '+cols,'bivariate')
h=save(sens,'panel tree method trait niche r df','sensitivity')
key=['panel','n','trait','niche']
u=r.groupby(key).agg(spearman=('spearman','first'),pearson=('pearson','first'),BM=('BM_r','median'),BM_min=('BM_r','min'),BM_max=('BM_r','max'),BM_p_max=('BM_p','max'),OU=('OU_r','median'),OU_adv=('OU_advantage','median'),OU_wins=('OU_advantage',lambda x:sum(x>2))).reset_index()
for method in h.method.unique():
 u=u.merge(h[h.method==method].groupby(['panel','trait','niche']).r.median().rename('adjusted_'+method),on=['panel','trait','niche'],how='left')
u['q_panel']=u.groupby('panel').BM_p_max.transform(false_discovery_control)
# Count the same test once even if panels have identical members for that pair.
from hashlib import sha256
sigs={k:sha256(' '.join(sorted(v for a,v in members if a==k)).encode()).hexdigest() for k in u.panel.unique()}
u['cohort']=u.panel.map(sigs).str[:12]
unique=['cohort','trait','niche']
unique_rows=u.drop_duplicates(unique).copy()
unique_rows['q_all']=false_discovery_control(unique_rows.BM_p_max)
u=u.merge(unique_rows[unique+['q_all']],on=unique)
print('unique',len(unique_rows),flush=True)
u.to_csv('summary.csv',index=False)
m['bounded']=m.profile_lo.notna()&m.profile_hi.notna()
m.groupby(['panel','n','variable']).agg(best=('winner',lambda x:x.mode().iloc[0]),OU_adv=('OU_advantage','median'),wins=('OU_advantage',lambda x:sum(x>2)),bounded=('bounded','sum'),half_Myr=('half_Myr','median'),lo=('profile_lo',lambda x:x.fillna(0).median()),hi=('profile_hi',lambda x:x.fillna(np.inf).median())).to_csv('half.csv')
pd.DataFrame(members,columns=['panel','species']).to_csv('members.csv',index=False)
