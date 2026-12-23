"""Joint contrasts on exactly matched shots. Run from this directory."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent.parent),str(here.parent)]
from fit import *
env=pd.read_csv('profiles.csv')
def data(sc='primary'):
 return d.merge(env[env.scenario==sc],on='f',validate='many_to_one')
def design(a,terms,case='main',rho=.02,tree=K):
 ms=[build(a.assign(C=a[k]),'response',case,rho,tree) for k in terms]
 y,_,B,_,info,labels=ms[0]
 X=np.column_stack([m[1] for m in ms])
 V=np.mean([m[3] for m in ms],0)
 return y,X,B,V,info,len(labels)
def estimate_pair(a,terms,case='main',rho=.02,tree=K):
 y,X,B,V,info,ncol=design(a,terms,case,rho,tree)
 beta,G,var,_=reml(y,X,B,V)
 rows=[]
 for i,k in enumerate(terms):
  j=ncol*i+1;se=np.sqrt(G[j,j]);ci=t.ppf(.975,info[-1]-1)*se
  rows.append(['+'.join(terms),k,*info,beta[j],se,beta[j]-ci,beta[j]+ci,2*t.sf(abs(beta[j]/se),info[-1]-1),var[0]])
 return rows
if __name__=='__main__':
 rows=[]
 for sc in env.scenario.unique():
  a=data(sc)
  for terms in [['d30'],['gap7'],['gap6'],['d30','gap7'],['d30','gap6'],['d30','d25'],['d30','pai'],['occupied','gap7']]:
   cases=[('main',.02)]
   if sc=='primary':
    cases+=[('main',0),('main',.1)]+[(k,.02) for k in ['family','n10','effort','AR','no_common','forcedK']]
   for case,rho in cases:
    for row in estimate_pair(a,terms,case,rho):rows.append([sc,case,rho,*row])
 labels='model field rows taxa forests beta se lo hi nominal first_variance'.split()
 r=pd.DataFrame(rows,columns=['scenario','case','rho']+labels)
 r.to_csv('estimates.csv',index=False)
 print(r.query("scenario=='primary' and case=='main' and rho==.02").round(4).to_string(index=False),flush=True)
 a=data()
 e=a.drop_duplicates('f').assign(grid30=lambda x:x.f.map(F.set_index('f').p6))
 e[['d25','d30','gap6','gap7','occupied','pai','grid30','increment']].corr().to_csv('correlation.csv')
 tests=[]
 for terms in [['d30'],['gap7'],['d30','gap7'],['d30','gap6']]:
  for field in ['f','key']:
   for key in filter_d(a,True)[field].unique():
    for row in estimate_pair(a[a[field]!=key],terms):tests.append([field,key,*row])
  for i,mat in enumerate(trees):
   for row in estimate_pair(a,terms,tree=mat):tests.append(['tree',i,*row])
 v=pd.DataFrame(tests,columns=['deletion','id']+labels)
 v.to_csv('influence.csv',index=False)
 print(v.groupby(['model','field','deletion']).beta.agg(['min','max']).round(3))
