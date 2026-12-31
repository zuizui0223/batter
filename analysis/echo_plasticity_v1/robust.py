from plastic import *
EU=['Aargau','Bavarian','Thayatal']
rows=[]
def audit(v,label,metric='op',omit='',perm=1999):
 v=v.reset_index(drop=True)
 h=makepairs(v)
 if len(h)<4:return
 h['guild']=v.guild.values[h.index1A]
 if label=='stable':h=h[h.gapA*h.gapB>0].copy()
 if label=='decisive':h=h[(abs(h.gapA)>.1)&(abs(h.gapB)>.1)].copy()
 ids=h.bat1+'|'+h.bat2+'|'+h.method
 w=1/ids.map(ids.value_counts()).values;w/=w.sum()
 y=(abs(h.gapB)-abs(h.gapA)).values
 flip=(h.gapA*h.gapB<0);tie=np.isclose(h.gapA*h.gapB,0,atol=1e-14)
 f=v.drop_duplicates('forest').set_index('forest')
 x=f[metric].values
 A=f.index.get_indexer(h.forestA);B=f.index.get_indexer(h.forestB)
 groups=v.groupby('forest').method.apply(lambda a:','.join(sorted(set(a)))).reindex(f.index)
 if label!='method_only':groups+=np.where(f.index.isin(EU),'EU','other')
 rng=np.random.default_rng(9437)
 ix=np.tile(np.arange(len(f)),(perm+1,1))
 for j in groups.groupby(groups).indices.values():ix[1:,j]=rng.permuted(ix[1:,j],axis=1)
 X=x[ix[:,B]]-x[ix[:,A]]
 if label=='effort':
  l=v.n.values
  L=(np.log(l[h.index1B])+np.log(l[h.index2B])-np.log(l[h.index1A])-np.log(l[h.index2A]))/2
  X-=((X@(w*L))/(L@(w*L)))[:,None]*L
 def calc(w):
  b=(X@(w*y))/((X**2)@w)
  return b[0],(abs(b)>=abs(b[0])-1e-10).mean() if perm else np.nan
 slope,pv=calc(w)
 pair_delta=w@(np.sign(x[B]-x[A])*y)
 ids2=ids[~tie]
 rate=flip[~tie].groupby(ids2).mean().mean()
 W=abs(h.gapA.values);Z=abs(h.gapB.values)
 rows.append([label,omit,len(set(h.forestA)|set(h.forestB)),ids.nunique(),len(h),rate,w@np.where(x[B]>x[A],W,Z),w@np.where(x[B]>x[A],Z,W),pair_delta,w@abs(y),slope,pv])
v=panel()
for l in ['main','effort','stable','decisive','method_only']:audit(v,l)
for l in ['nonEU','capture','acoustic','fruit','insects','bones','three']:audit(panel(mode=l),l)
for n in [6,10,20]:audit(panel(cut=n),'n'+str(n))
for j in v.forest.unique():audit(panel(omit=j),'drop',omit=j,perm=0)
for j in v.bat.unique():audit(v[v.bat!=j],'sp',omit=j,perm=0)
for l in ['ten','fifteen','days','overlap','wide','near','hq']:audit(panel(l),l)
audit(v,'sparse','sparse')
d=repeated(c.dropna(subset=['guild']).merge(e.query('label=="main"'),on='forest'))
audit(d,'no_trait_filter')
q=pd.DataFrame(rows,columns='case omit forests pairs comparisons reversal less_open more_open delta absolute_change slope_per_m shuffle'.split())
q.to_csv('compression.csv',index=False)
print(q.query('case not in ["drop","sp"]').round(3).to_string(index=False))
print(q.groupby('case').slope_per_m.agg(['min','max']).loc[['drop','sp']])
