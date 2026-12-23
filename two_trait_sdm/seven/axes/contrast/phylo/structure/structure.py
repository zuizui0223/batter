"""Run in structure/. Each landscape descriptor replaces the previous C predictor."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from fit import *
env=pd.read_csv('environment.csv')
primary=['d0','d5','d10','d15','d20','d25','gap','heterogeneity']
extra=['centroid','pgap','total_density','low_share','grid_centroid']+['grid'+str(i*5) for i in range(7)]
def cohort(scenario='primary'):
 e=env[env.scenario==scenario].copy()
 e=e.merge(F[['f','C']+['p'+str(i) for i in range(7)]].rename(columns={'C':'grid_centroid',**{'p'+str(i):'grid'+str(i*5) for i in range(7)}}),on='f')
 return d.merge(e,on='f',validate='many_to_one')
def model(a,name,case='main',rho=.02,endpoint='response',tree=K):
 x=a.assign(C=a[name])
 r=estimate(x,endpoint,case,rho,tree)
 return [*r[1][:3],*r[1][4:],r[0][4],r[2][4]]
if __name__=='__main__':
 rows=[]
 for sc in env.scenario.unique():
  a=cohort(sc)
  for name in primary+extra:
   for case,rho,end in [('main',.02,'response')]+([('main',0,'response'),('main',.1,'response'),('main',.02,'share'),('forcedK',.02,'response'),('AR',.02,'response'),('effort',.02,'response'),('family',.02,'response'),('n10',.02,'response'),('no_common',.02,'response')] if sc=='primary' else []):
    rows.append([sc,name,case,rho,end,*model(a,name,case,rho,end)])
 labels='rows taxa forests pc1 se lo hi phyvar speciesvar residvar digit mass'.split()
 r=pd.DataFrame(rows,columns=['scenario','environment','case','rho','endpoint']+labels)
 r.to_csv('models_structure.csv',index=False)
 print(r.query("scenario=='primary' and endpoint=='response' and case=='main' and rho==.02")[['environment','pc1','lo','hi']].round(3).to_string(index=False),flush=True)
 a=cohort()
 a.drop_duplicates('f')[primary+extra].corr().to_csv('correlations.csv')
 tests=[]
 for name in primary+['centroid','grid_centroid','grid30']:
  for field in ['f','key']:
   for key in filter_d(a,True)[field].unique():
    tests.append([name,field,key,*model(a[a[field]!=key],name)])
  for i,mat in enumerate(trees):tests.append([name,'tree',i,*model(a,name,tree=mat)])
 pd.DataFrame(tests,columns=['environment','field','id']+labels).to_csv('robustness.csv',index=False)

