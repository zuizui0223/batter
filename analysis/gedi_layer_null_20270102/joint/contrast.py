from cohort import *
out=[]
def assess(v):
 results=[]
 high=v[v.food>=.8]
 for g in [v[group(v)=='mid'],high[high.sound>=.8],high[high.sound<.8]]:
  results.append(g[Y].mean().values)
 results.append(results[1]-results[2])
 for u in [v,high]:
  x=u[['sound','food','size','mass','kin','dwing','capture']].astype(float)
  x=(x-x.groupby(u.guild).transform('mean')).values
  results.append(np.linalg.lstsq(x,u[Y].values,rcond=None)[0][0]*.2)
 x=v[['joint','dwing','size','mass','kin','capture']].astype(float)
 x.insert(0,'sq',(x.joint-.65)**2)
 x=(x-x.groupby(v.guild).transform('mean')).values
 results.append(np.linalg.lstsq(x,v[Y].values,rcond=None)[0][0]*.2**2)
 return np.array(results)
for label,h in [('same',D[D.same]),('fruit',D[D.fruit]),('environment',D[D.same].dropna(subset=E[:4])),('capture',D[D.same&(D.method=='capture')]),('fine_matched',D[D.same&D.pair.isin(P.dropna(subset=['fine']).index)])]:
 v=collapse(h);h=h[h.pair.isin(v.index)]
 f=set(h.f)|set(h.u)
 a=assess(v)
 j=np.array([assess(collapse(h[(h.f!=k)&(h.u!=k)])) for k in f])
 ci=j.std(0)*np.sqrt(len(f)-1)*t.ppf(.975,len(f)-1)
 for i,k in enumerate(['middle','both_high','food_high_sound_lower','both_minus_foodonly','sound_slope','sound_slope_highfood','curvature']):
  for l,y in enumerate(Y):
   out.append([label,k,y,a[i,l],a[i,l]-ci[i,l],a[i,l]+ci[i,l]])
 print(label,len(v),v.groupby([v.food>=.8,v.sound>=.8]).size().to_dict())
o=pd.DataFrame(out,columns='sample contrast y beta lo hi'.split());o.to_csv('extra.csv',index=False)
print(o.query("sample=='same' or (y=='rank' and contrast in ['middle','both_minus_foodonly','curvature'])").round(3).to_string(index=False))
