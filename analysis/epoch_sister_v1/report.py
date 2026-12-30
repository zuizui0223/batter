from run import *
for path in ['main','sens']:
 f=pd.read_csv(path+'.csv',float_precision='round_trip')
 for i,u in f[~f.ok].iterrows():
  L,z,Z=inputs(u.tag,u.tree,u.adj);Y=np.column_stack([Z[u.trait],Z[u.niche]])
  o=np.zeros(2)
  assert len(u.model)==2
  def fun(p):
   return score(len(z),L,Y,np.log(2)/u.half_t,np.log(2)/u.half_n,u.cut,*['SNT'.index(k) for k in u.model],p[1],p[2],p[0],o)
  res=minimize(fun,[u.rho,u.old,u.recent],method='Powell',bounds=[(-.98,.98),(-2,2),(-2,2)],options={'xtol':1e-9,'ftol':1e-10})
  assert res.success and res.fun<=u.dev+1e-5
  f.loc[i,['rho','old','recent','dev','aicc','sd_t','sd_n','ok']]=[*res.x,fun(res.x),res.fun+m.penalty(u.n,7),*o,True]
 f.to_csv(path+'.csv',index=False)
df=pd.concat([pd.read_csv(k+'.csv') for k in ['main','sens']])
assert len(df)==2695 and df.ok.all()
rows=[]
for label,g in df.groupby(['tag','adj','cut','trait','niche','n']):
 a=g.pivot(index='tree',columns='model',values='aicc')
 b=g[g.model=='TN'];fixed=a[['T','N','S']].min(axis=1)
 diff=fixed-a.TN
 other=a.drop(columns='TN').min(axis=1)-a.TN
 h=b[['half_t','half_n']].max(axis=1)
 rows.append([*label,len(a),*[(a[k]-a.TN).median() for k in ['NT','TT','NN','T','N','S']],diff.median(),(diff>2).sum(),(other>2).sum(),(other>=0).sum(),(fixed-a.min(axis=1)<1e-5).sum(),b.half_t.median(),b.half_n.median(),(2**(-b.cut/h)).median(),(b.old.abs()<1e-6).sum()])
s=pd.DataFrame(rows,columns='tag adj cut trait niche n trees vsNT vsTT vsNN vsT vsN vsS vs_fixed gain2 unique2 first fixed_first ht hn retention zeroOld'.split())
s.to_csv('result.csv',index=False)
print(s[s.trees==20].round(3).to_string(index=False))
print('gain2 total',s.groupby(['adj','cut','trees'])[['gain2','unique2']].sum())
