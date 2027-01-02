exec(open('interaction.py').read().split('R=[];L=[]')[0])
def stat(v,n):
 r={}
 for k in ['gap','dirwing','sitegap']:r[k]=v[k].mean()
 r['apart']=abs(v.co-v.delta).mean();r['together']=abs(v.co).mean()
 for c in [[],E[:n]] if n else [[]]:
  X=v[['gap','dwing','dsound']+controls+c].astype(float)
  X=(X-X.groupby(v.guild).transform('mean')).values
  b=np.linalg.lstsq(X[:,1:],X[:,0],rcond=None)[0]
  for j,k in enumerate(['wing','sound']):r[k+('Env' if c else '')]=b[j]
 return pd.Series(r)
rows=[]
for name,h,n in [('same',D[D.same],0),('sameGEDI',D[D.same],3),('fruitENV',D[D.fruit],4),('same4',D[D.same&(D.n>=4)],0),('sameCapture',D[D.same&(D.method=='capture')],0)]:
 h=h.dropna(subset=E[:n])
 v=collapse(h,n)
 h=h[h.pair.isin(v.index)];fs=sorted(set(h.f)|set(h.u))
 b=stat(v,n)
 j=pd.DataFrame([stat(collapse(h[(h.f!=k)&(h.u!=k)],n),n) for k in fs])
 ci=j.std(ddof=0)*np.sqrt(len(fs)-1)*t.ppf(.975,len(fs)-1)
 for k in b.index:rows.append([name,k,len(fs),len(v),b[k],b[k]-ci[k],b[k]+ci[k]])
 if name=='same':
  v['apart']=abs(v.co-v.delta);v['together']=abs(v.co)
  for k in ['dwing','dsound']:
   v.groupby(pd.qcut(v[k],3),observed=True)[[k,'apart','together','gap','sitegap','uncorrected','dirwing']].agg(['mean','size']).to_csv(k+'.csv')
o=pd.DataFrame(rows,columns='name term groups pairs beta lo hi'.split())
o.to_csv('detail.csv',index=False)
print(o[(o.name=='same')|o.term.str.startswith(('wing','sound'))].round(3))
