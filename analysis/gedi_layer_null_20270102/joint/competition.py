from paired import *
d=pd.read_csv('../inputs/diet_matrix.csv',index_col=0)
P['fine']=[np.minimum(d.loc[a].values,d.loc[b].values).sum() for a,b in zip(P.a,P.b)]
def model(v,food):
 f=v[food].values
 X=np.c_[v.dwing,v.dsound,f,f*v.dwing,f*v.dsound,v['size'],v.kin,v.capture]
 w=pd.DataFrame(np.c_[X,v.gap,v.dirwing,v.sitegap])
 W=(w-w.groupby(v.guild.values).transform('mean')).values
 return np.linalg.lstsq(W[:,:8],W[:,8:],rcond=1e-8)[0][2:5,:]
for label,h in [('same',D[D.same]),('fruit',D[D.fruit]),('all',D)]:
 V=collapse(h)
 for food in ['food','fine']:
  v=V.dropna(subset=[food])
  z=h[h.pair.isin(v.index)]
  fs=set(z.f)|set(z.u)
  jk=np.array([model(collapse(z[(z.f!=i)&(z.u!=i)]),food) for i in fs])
  ci=jk.std(0)*np.sqrt(len(fs)-1)*t.ppf(.975,len(fs)-1)
  print(label,food,len(v),len(fs),'SD',v[food].std().round(2))
  print(np.c_[model(v,food),ci].round(3))
