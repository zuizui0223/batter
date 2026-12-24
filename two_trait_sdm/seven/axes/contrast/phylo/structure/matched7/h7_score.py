"""Replay the same evaluation operator on out-of-fold hierarchical predictions."""
from h7 import *
from types import FunctionType
def scorer(z):
 def read(a,b,mode,model,penalty,scenario):
  assert not set(a.f)&set(b.f)
  k=str(folds.index(tuple(sorted(b.f.unique()))))
  return z[k+'p'],z[k+'Q'],None
 return FunctionType(evaluate.__code__,dict(evaluate.__globals__,fit=read))
def report():
 results=[];links=[];diag=[];forest=[];dy=[];held=[];three=[]
 for i,(m,rho,mode) in enumerate(configs):
  with np.load('tmp_h7_'+str(i)+'.npz') as z:
   a,e,t,p=scorer(z)(data,mode,m,None,None)
   assert len(e)==284 and e.stable.sum()==205
   old=pd.read_csv('pc7_dyads.csv')
   assert np.allclose(e.delta,old.delta)
   assert e[['a','b','f1','f2','p1','p2']].equals(old[['a','b','f1','f2','p1','p2']])
   for which in ['all','mapped','omit_common']:
    results.append(dict(config=i,model=m,rho=rho,mode=mode,subset=which,**subset(a,e,t,p,which)))
   links.append(aggregate(e[e.stable==1])[['delta','estimate','change','magnitude','error','direction']].reset_index().assign(config=i))
   diag.append(pd.read_csv('tmp_f_'+str(i)+'.csv').assign(config=i))
   forest.append(a.assign(config=i));dy.append(e.assign(config=i));three.append(t.assign(config=i))
   if i==0:
    p.to_csv('h7_held.csv',index=False)
    e.to_csv('h7_pairs.csv',index=False)
   print(i,flush=True)
 out=pd.DataFrame(results)
 out.to_csv('h7_tests.csv',index=False)
 for name,rows in [('links',links),('fits',diag),('forest',forest),('three',three)]:
  pd.concat(rows).to_csv('h7_'+name+'.csv',index=False)
 temp=pd.concat(dy)
 rows=[]
 for key,e in temp.groupby('config'):
  v=e[e.stable==1]
  w=v.groupby(['a','b'])[['direction','change','magnitude','error']].mean().mean()
  u=e.dropna(subset=['stable']).groupby(['a','b'])[['stable','conserved','correct_both']].mean().mean()
  rows.append(dict(config=key,**w,**u))
 pd.DataFrame(rows).to_csv('h7_dyad_weights.csv',index=False)
 print(out.query('subset=="all" or config==0')[['config','subset','mae','rank','stable','conserved','correct_both','rev_hit','change','magnitude','error','direction','tv3']].round(4).to_string(index=False))
if __name__=='__main__':report()
