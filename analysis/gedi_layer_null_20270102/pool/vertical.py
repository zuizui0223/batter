import sys
sys.path.insert(0,'../joint')
import os
os.chdir('../joint')
from cohort import *
os.chdir('../pool')
a=pd.read_csv('opportunities.csv')
keys=['method','a','b']
co=a[a.recorded][keys+['forest']].rename(columns={'forest':'f'})
cand=a[keys+['forest']].rename(columns={'forest':'u'})
h=D.merge(co,on=keys+['f'],validate='m:1').merge(cand,on=keys+['u'],validate='m:1')
def classify(v):
 return {'all':np.ones(len(v),bool),'both':(v.food>=.8)&(v.sound>=.8),'food_only':(v.food>=.8)&(v.sound<.8),'other':v.food<.8,'fruit':v.fruit,'extreme':(v.food>=.9)&(v.sound>=.9)}
def stats(v):
 out=[]
 for k,i in classify(v).items():
  s=v[i]
  out.append([s.prerank.mean(),s.postrank.mean(),s['rank'].mean(),s.aligned.mean(),s.gap.mean(),s.sitegap.mean()])
 out.append(np.subtract(out[1],out[2]))
 return np.array(out)
def reg(v,n):
 x=v[['joint','dwing','size','mass','kin','capture']+E[:n]].astype(float)
 x=(x-x.groupby(v.guild).transform('mean')).values
 return np.linalg.lstsq(x,v[['rank','aligned','gap']].values,rcond=None)[0][0]*.2
res=[];adj=[]
for name,d,n in [('pool',h,0),('capture',h[h.method=='capture'],0),('raw',h,0),('environment',h.dropna(subset=E[:4]),4),('legacy',D[D.same],0)]:
 def get(d):return collapse(d,n,name=='raw')
 v=get(d);d=d[d.pair.isin(v.index)]
 if name=='pool':v.to_csv('matched.csv')
 fs=sorted(set(d.f)|set(d.u));sp=sorted(set(v.a)|set(v.b))
 J=[get(d[(d.f!=i)&(d.u!=i)]) for i in fs]
 fac=t.ppf(.975,len(fs)-1)*np.sqrt(len(fs)-1)
 A=stats(v);H=np.std([stats(w) for w in J],axis=0)*fac
 for i,(k,mask) in enumerate(list(classify(v).items())+[('both_minus_food_only',v.food>=.8)]):
  x=v[mask]
  for j,y in enumerate(['pre','post','rank','aligned','gap','sitegap']):
   res.append([name,k,y,len(fs),len(sp),len(x),A[i,j],A[i,j]-H[i,j],A[i,j]+H[i,j]])
 b0=reg(v,n);half=np.std([reg(w,n) for w in J],axis=0)*fac
 for j,y in enumerate(['rank','aligned','gap']):adj.append([name,y,len(v),b0[j],b0[j]-half[j],b0[j]+half[j]])
o=pd.DataFrame(res,columns='model subset response scope_forests scope_species pairs beta lo hi'.split())
o.to_csv('vertical.csv',index=False)
p=pd.DataFrame(adj,columns='model response pairs beta lo hi'.split());p.to_csv('adjusted.csv',index=False)
print(o.query("model=='pool' and response!='sitegap'").round(3).to_string(index=False))
print(p.round(3))
