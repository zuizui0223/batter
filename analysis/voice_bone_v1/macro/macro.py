"""Run from voice_bone_v1/macro/."""
import sys,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent))
from common import *
from scipy.stats import rankdata
R=np.random.default_rng(12252026)
def links(data):
 a=data[['landscape_id','panel_id','taxon_key','q','n']].rename(columns=dict(landscape_id='f',panel_id='p',taxon_key='s'))
 b=a.merge(a,on=['f','p'],suffixes=('1','2')).query('s1 < s2')
 b['dif']=b.q1-b.q2
 c=b.groupby(['s1','s2','f']).dif.mean().round(11).reset_index()
 c=c[c.dif!=0]
 w=c.merge(c,on=['s1','s2'],suffixes=('1','2')).query('f1 < f2').copy()
 w['order']=(w.dif1*w.dif2>0).astype(float)
 w['gap']=(abs(w.dif1)+abs(w.dif2))*50
 w['change']=abs(abs(w.dif1)-abs(w.dif2))*100
 return w
def dyads(w):
 return w.groupby(['s1','s2'])[['order','gap','change']].mean().reset_index()
def score(w,x,label,case,n):
 v=dyads(w)
 if len(v)<4:return
 s=pd.Index(sorted(set(v.s1)|set(v.s2)));i=s.get_indexer(v.s1);j=s.get_indexer(v.s2)
 t=SP.loc[s,x].to_numpy()
 Y=rankdata(v[['order','gap','change']].values,axis=0)
 Y-=Y.mean(0);Y/=np.where(Y.std(0)>0,np.sqrt((Y**2).sum(0)),np.nan)
 def corr(A):
  m=rankdata(abs(A[:,i]-A[:,j]),axis=1)
  m-=m.mean(1,keepdims=True)
  return (m@Y)/np.sqrt((m*m).sum(1,keepdims=True))
 obs=corr(t[None,:])[0];p=[]
 if n:
  C=np.linalg.cholesky(cov_of(s)+np.eye(len(s))*1e-8)
  for mode in range(2):
   hits=np.zeros(3)
   for k in range(0,n,250):
    m=min(250,n-k)
    z=R.standard_normal((m,len(s)))@C.T if mode else R.permuted(np.tile(t,(m,1)),axis=1)
    hits+=(abs(corr(z))>=abs(obs)-1e-10).sum(0)
   p.append((hits+1)/(n+1))
 else:p=[np.full(3,np.nan)]*2
 dist=abs(t[i]-t[j]);far=dist>np.median(dist)
 for l,y in enumerate(['order','gap','change']):
  if not np.isfinite(obs[l]):continue
  rows.append([label,case,y,len(set(w.f1)|set(w.f2)),len(s),len(v),len(w),v[y].mean(),v[y][~far].mean(),v[y][far].mean(),obs[l],p[0][l],p[1][l]])
rows=[];full=[]
for label,h,x in [('bone',ph,'lr'),('voice',ie,'lb')]:
 h=h[h[x].notna()]
 w=links(h);full.append(w.assign(group=label))
 score(w,x,label,'main',9999)
 score(links(h[h.n>=10]),x,label,'n10',1999)
 score(w[w.order==1],x,label,'stable',1999)
 score(links(h[(h.landscape_id!='Madre_Selva')|h.panel_id.str.contains('pooled')]),x,label,'pooled',0)
 for f in sorted(set(w.f1)|set(w.f2)):score(w[(w.f1!=f)&(w.f2!=f)],x,label,'omit_'+f,0)
 for s in sorted(set(w.s1)|set(w.s2)):score(w[(w.s1!=s)&(w.s2!=s)],x,label,'drop_'+s,0)
o=pd.DataFrame(rows,columns='group case outcome forests species dyads comparisons mean near far rho shuffle tree'.split())
m=o.case=='main';p=o.loc[m,['shuffle','tree']].max(axis=1).sort_values()
o.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
o.to_csv('summary.csv',index=False)
pd.concat(full).to_csv('links.csv',index=False)
print(o[o.case.isin(['main','n10','stable'])].round(4).to_string(index=False))
print(o[o.case.str.startswith('omit_')].groupby(['group','outcome']).rho.agg(['min','max']))

