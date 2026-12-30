from run import *
f=pd.read_csv('sens.csv',float_precision='round_trip')
for i,r in f[~f.ok].iterrows():
 L,Z=inputs(r.tag,int(r.tree),r.adj)
 Y=np.column_stack([Z[r.trait],Z[r.niche]])
 assert r.model=='both_S'
 p=r[cols[-7:]].to_numpy(dtype=float)
 obj=lambda u:score(len(Y),L,Y,u,r.eta)
 assert abs(obj(p)-r.dev)<1e-6
 res=minimize(obj,p,method='L-BFGS-B',bounds=[(-6,2.5)]*2+[(-6,3)]*2+[(-.97,.97)]*2+[(-2.5,2.5)],options={'maxiter':1000,'maxls':100,'ftol':1e-10})
 print(res.success,res.fun-r.dev)
 assert res.success and res.fun<=r.dev+1e-6
 f.loc[i,cols[-7:]]=res.x
 f.loc[i,['dev','aicc']]=[res.fun,res.fun+m.penalty(len(Y),7)]
 f.loc[i,'ok']=True
f.to_csv('sens.csv',index=False)
