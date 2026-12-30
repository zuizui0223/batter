"""python3 check.py : could the number of plants or studies per species make the difference? (added after the result)"""
src=open('birds.py').read().split("out=[]\nfor nm,d in")[0]; exec(src)
from scipy.stats import norm
print('plants and studies behind each species value'); q=X.groupby(['group','world','consumer']).agg(plants=('known','sum'),studies=('study','nunique')).groupby(['group','world']); print(pd.concat([q.plants.describe()[['25%','50%','75%']].add_prefix('plants '),q.studies.describe()[['50%','mean']].add_prefix('studies ')],axis=1).round(1).to_string())
print('\n1. rows with a single known plant (no averaging): share of rows under 10 m, one vote per species'); o1=X[X.known==1]; s=o1.assign(low=(o1.value<T10)).groupby(['group','world','consumer']).low.mean().reset_index(); print(s.groupby(['group','world']).low.agg(['size','mean']).round(3).to_string())
def did(d,f,B=4999,seed=2):
    g=np.random.default_rng(seed); K={k:v.reset_index(drop=True) for k,v in d.groupby(['group','world'])}; P={k:(pd.factorize(v.study)[0],v) for k,v in K.items()}; ob={k:f(v,np.ones(len(v))) for k,v in K.items()}; h=lambda o:(o['bat','New']-o['bat','Old'])-(o['bird','New']-o['bird','Old']); z=[]
    for _ in range(B): z.append(h({k:f(v,np.bincount(g.integers(0,si.max()+1,si.max()+1),minlength=si.max()+1)[si]) for k,(si,v) in P.items()}))
    z=np.array(z); z=z[np.isfinite(z)]; return ob,h(ob),np.quantile(z,[.025,.975]),min(1,2*min((1+(z<=0).sum()),(1+(z>=0).sum()))/(len(z)+1))
def lowshare(v,m): c=pd.factorize(v.consumer)[0]; n=np.bincount(c,m); t=np.bincount(c,m*(v.value.values<T10)); ok=n>0; return (t[ok]/n[ok]).mean()
ob,d,ci,p=did(o1,lowshare); print('   bats minus birds %.3f [%.3f, %.3f] P %.4f'%(d,*ci,p))
print('\n2. between-species spread after removing sampling noise (variance component, study rows as replicates)')
def vc(v,m):
    w=m*1.; c=pd.factorize(v.consumer)[0]; y=v.value.values; n=np.bincount(c,w); ok=n>0; mu=np.bincount(c,w*y)[ok]/n[ok]; rep=n>1; wv=(np.bincount(c,w*(y-(np.bincount(c,w*y)/np.maximum(n,1e-9))[c])**2)[rep]).sum()/np.maximum((n[rep]-1).sum(),1); s2=mu.var(ddof=1)-wv*(1/n[ok]).mean(); return np.sqrt(max(s2,1e-3))
for nm,d_ in(('all',X),('2+ plants per row',X[X.known>=2])): ob,d,ci,p=did(d_,lambda v,m:np.log(vc(v,m)),2999); print('  ',nm,{f'{a} {b}':round(float(np.exp(x)),2) for (a,b),x in ob.items()},'log ratio, bats minus birds %.2f [%.2f, %.2f] P %.4f'%(d,*ci,p))
print('\n3. same number of plants: 3-10 plants known per species'); q=X.groupby(['group','world','consumer']).agg(v=('value','mean'),k=('known','sum')).reset_index(); e=q[q.k.between(3,10)]; print(e.groupby(['group','world']).v.agg(size='size',sd='std',low=lambda v:(v<T10).mean(),q10=lambda v:np.exp(v.quantile(.1))).round(2).to_string())
print('\n4. leave one study out, share under 10 m, Old World bats and birds'); r=[]
for g_ in('bat','bird'):
    d_=X[(X.group==g_)&(X.world=='Old')]; v=[(table(d_[d_.study!=s_]).value<T10).mean() for s_ in d_.study.unique()]; r.append((g_,round(min(v),3),round(max(v),3)))
print(r); print('\n5. New World low-plant bats:',q[(q.group=='bat')&(q.world=='New')&(q.v<T10)].sort_values('v').assign(m=lambda x:np.exp(x.v).round(1))[['consumer','m','k']].values.tolist()); print('   lowest Old World bats:',q[(q.group=='bat')&(q.world=='Old')].sort_values('v').head(8).assign(m=lambda x:np.exp(x.v).round(1))[['consumer','m','k']].values.tolist())
z=X[(X.group=='bird')&(X.world=='Old')].groupby('region').agg(sp=('consumer','nunique'),studies=('study','nunique')); zz=table(X[(X.group=='bird')&(X.world=='Old')]); print('\n6. Old World birds by region'); w=X[(X.group=='bird')&(X.world=='Old')].groupby(['region','consumer']).value.mean().groupby('region').agg(low=lambda v:(v<T10).mean(),sd='std'); print(z.join(w).round(2).to_string())
