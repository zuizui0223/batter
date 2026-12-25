from adjusted_fit import *
from scipy.optimize._numdiff import approx_derivative
E=env.join(pd.read_csv('controls.csv').set_index('f'),how='inner')
assert len(E)==15
comm=pd.crosstab(d[d.ac==0].f,d[d.ac==0].s).gt(0).astype(float)
L=pd.read_csv(folder.parent/'links.csv' if folder!=Path('.') else 'links.csv').query("group=='bone'").copy()
L=L[L.f1.isin(E.index)&L.f2.isin(E.index)].rename(columns={'s1':'sa','s2':'sb'})
L['held']=L.f1+'|'+L.f2;L['p1']=L.f1;L['p2']=L.f2
L['delta']=abs(L.dif2)-abs(L.dif1);L['stable']=L.order==1
def build(e,reg,key,case):
 train=reg!=key
 names=['tree','elevation','season','npp']
 if case=='grid':names[1]='grid_alt'
 if case=='both_alt':names.append('grid_alt')
 if case=='geo':names+=['lat','lon']
 if case=='unadjusted':names=[]
 if case=='no_tree':names.remove('tree')
 names+=['temperature']
 y=e[names].copy()
 y-=y.groupby(reg).transform('mean')
 scales=y.loc[train].std()
 y=(y/scales).clip(-2.5,2.5)
 if case not in ['no_roster','unadjusted']:
  m=comm.loc[e.index].copy()
  m-=m.groupby(reg).transform('mean')
  m=m.loc[:,m.loc[train].std()>1e-9]
  m/=np.sqrt(m.loc[train].var().sum())
  y=y.join(m.add_prefix('sp_'))
 assert np.isfinite(y.values).all()
 return y,scales.temperature
def task(arg):
 mode,scheme,case,key=arg
 e=E.loc[g.index] if mode=='seven' else E
 if case=='no_mocoa':e=e.drop('Mocoa')
 if case.startswith('omit:'):e=e.drop(case.split(':')[1])
 reg=blocks(e,scheme)
 tr=reg.index[reg!=key];te=reg.index[reg==key]
 z=pair.copy() if mode=='seven' else L.copy()
 z['region']=z.f1.map(reg)
 z=z[z.region==z.f2.map(reg)].copy()
 a=z[(z.region!=key)&z.stable]
 b=z[z.region==key].copy()
 assert set(a.f1).union(a.f2).issubset(set(tr)) and set(b.f1).union(b.f2).issubset(set(te))
 X,sd=build(e,reg,key,case)
 coef=[]
 for temp,name in [(False,'base'),(True,'plus')]:
  x=X if temp else X.drop(columns='temperature')
  if mode=='seven':
   t=d[d.f.isin(tr)];u=d[d.f.isin(te)]
   prior={'tight':.10,'moderate':.18}.get(case,.35)
   pred,v=adjusted_fit(t,u,x,prior)
   if scheme=='main' and case=='primary' and temp:
    check,_=adjusted_fit(t,u.assign(u=100,r=2,n=300,q=.45),x,prior)
    assert np.array_equal(pred.pred,check.pred)
    if key=='west':
     fun,opt=adjusted_fit(t,u,x,prior,check=True)
     assert abs(approx_derivative(lambda v:fun(v)[0],opt)-fun(opt)[1]).max()<.001
   p=pred.set_index(['p','s']).pred
   def diff(j):
    def one(sp):return p.reindex(pd.MultiIndex.from_frame(b[['p'+j,sp]])).values
    return one('sa')-one('sb')
   left,right=diff('1'),diff('2')
   assert np.all(left*right>=-1e-10)
   b[name+'rank']=((left*b.obs1>0)&(right*b.obs2>0))*1.
   b[name]=100*(abs(right)-abs(left))
  else:
   def to_matrix(h):return x.loc[h.f2].values-x.loc[h.f1].values
   M=to_matrix(a);w=weight(a)
   penalty={'tight':1.,'moderate':.3}.get(case,.10)
   v=np.linalg.solve(M.T@(M*w[:,None])+penalty*np.eye(M.shape[1]),M.T@(w*100*a.delta.values))
   b[name]=to_matrix(b)@v
   b[name+'rank']=np.nan
  if temp:coef=[v[x.columns.get_loc('temperature')],sd]
  b[name+'hit']=np.where(abs(b[name]*b.delta)<1e-10,.5,(b[name]*b.delta>0)*1.)
  b[name+'err']=abs(100*b.delta-b[name])
  b[name+'joint']=b[name+'hit']*b[name+'rank']
 b['gain']=b.baseerr-b.pluserr
 b['fixed']=100*abs(b.delta)
 b['model']=mode;b['case']=case;b['scheme']=scheme
 b['beta']=coef[0];b['sd']=coef[1]
 return b
schemes=['main','broad','longitude','west60']
cases=['primary','grid','both_alt','no_roster','tight','moderate','no_mocoa','unadjusted','geo','no_tree']
if __name__=='__main__':
 jobs=[(mo,sc,ca,k) for mo in ['seven','macro'] for sc in schemes for ca in (cases if sc=='main' else ['primary']) for k in sorted(blocks(E,sc).unique())]
 with Pool(4) as pool:runs=pool.map(task,jobs)
 A=pd.concat(runs,ignore_index=True)
 A[(A.scheme=='main')&A.case.isin(['primary','grid','both_alt'])]['model case region held sa sb p1 p2 stable delta base plus baserank plusrank'.split()].to_csv('thermal_pairs.csv.gz',index=False)
 res=[]
 for (mode,sc,ca),h in A.groupby(['model','scheme','case']):
  s=h[h.stable]
  scopes={'stable':s,'all':h,'other':s[(s.sa!='artibeus_lituratus')|(s.sb!='carollia_perspicillata')]}
  if mode=='seven':scopes.update(deep=s[s.deep==True],complete=s[s.complete==True])
  for tag,y in scopes.items():
   for region,z in [('mean',y),*list(y.groupby('region'))]:
    if not len(z):continue
    w=weight(z)
    cols='fixed basehit plushit baseerr pluserr gain baserank plusrank basejoint plusjoint'.split()
    res.append([mode,sc,ca,tag,region,z.region.nunique(),z.held.nunique(),len(z),z.groupby(['sa','sb']).ngroups,*[w@z[c] for c in cols],w@(z.beta/z.sd)])
 R=pd.DataFrame(res,columns='model scheme case scope region blocks edges rows dyads fixed dir0 dirT mae0 maeT gain rank0 rankT joint0 jointT slope'.split())
 R.to_csv('thermal_scores.csv',index=False)
 print(R.query("scheme=='main' and case=='primary' and scope=='stable'").round(3).to_string(index=False))

