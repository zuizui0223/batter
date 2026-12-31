from split import *
rows=[]
def analyze(v,label):
 h=data(v.reset_index(drop=True));s=h[h.stable].copy()
 for name,mask in [('stable',s.stable),('has_ref',s['rank']!=0),('agrees',s['rank']*s.gapA>0),('opposes',s['rank']*s.gapA<0),('no_ref',s['rank']==0)]:
  for ref in (['stable','external'] if name=='has_ref' else ['stable']):
   j=s[mask]
   if len(j)<2:continue
   a,b=ends(j,ref)
   x=a*j.direction.values;z=b*j.direction.values
   for subset,k in [('all',np.ones(len(j),bool)),('narrow',x+z>1e-9),('widen',x+z< -1e-9)]:
    if not k.any():continue
    w=weights(j[k]);u=x[k];d=z[k]
    rows.append([label,name,ref,subset,j[k].pair.nunique(),len(u),w@u,w@d,w@(u+d),w@((u>1e-9)&(d<=1e-9)),w@((u<=1e-9)&(d>1e-9)),w@((u>1e-9)&(d>1e-9)),w@(u>d+1e-9)])
for l in ['main','fruit','insects','capture','acoustic','nonEU','bones']:analyze(panel(mode=l),l)
analyze(panel('ten'),'ten');analyze(panel(cut=10),'n10')
analyze(repeated(c.dropna(subset=['guild']).merge(e.query('label=="main"'),on='forest')),'unfiltered')
r=pd.DataFrame(rows,columns='case selection assignment subset pairs comparisons lower_up upper_down compression lower_only upper_only both lower_larger'.split())
r.to_csv('drivers.csv',index=False)
print(r.query('case=="main" and (subset=="all" or selection=="stable")').round(4).to_string(index=False))
print(r.query('selection=="stable" and subset=="narrow"').round(3).to_string(index=False))
