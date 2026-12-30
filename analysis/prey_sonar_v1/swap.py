from spatial import *
from scipy.stats import false_discovery_control
d=pd.read_csv('sites.csv')
s=pd.read_csv('species.csv',index_col=0).loc[r['keys']]
rng=np.random.default_rng(3612)
out=[]
for tag,sel in [('insect',(s.diet_invertebrate_pct>=90)&s.diet_primary),('aerial',s.foraging_group=='aerial')]:
 for o in ['stems','tree','cover3']:
  z=d.groupby(['DataSource_ID','cell'])[[tag,o,'sparse']].mean().dropna().reset_index()
  z=z[z.groupby('DataSource_ID').cell.transform('size')>=2].reset_index(drop=True)
  g=z.DataSource_ID
  def center(x):return x-x.groupby(g).transform('mean')
  def scale(x):return center(x)/np.std(center(x))
  a,b=scale(z['sparse']),-scale(z[o]);X=np.array([a,b,scale(a*b)]).T
  M=r['mask'][sel.values][:,z.cell.astype(int)].T.astype(float)
  used=M.sum(0)>0
  m=M[:,used];m/=m.sum(1)[:,None];t=s[sel][used].copy()
  assert np.allclose(m@t.voice_low,z[tag])
  H=pd.get_dummies(g,dtype=float).values
  Y=m-H@np.linalg.pinv(H)@m
  q=np.linalg.pinv(X)@Y
  for col in ['voice_low','resid']:
   C=np.column_stack([np.ones(len(t)),t.mass,pd.get_dummies(t[['family','realm']],dtype=float)])
   y=t.voice_low.values
   if col=='resid':y=y-C@np.linalg.pinv(C)@y
   st=np.std(Y@y)
   if st<1e-9:continue
   block=t.index.str.split('_').str[0]
   p=np.tile(y,(9999,1));n=0
   for b0 in pd.unique(block):
    ix=np.flatnonzero(block==b0)
    if len(ix)<2:continue
    n+=len(ix);p[:,ix]=y[ix][np.argsort(rng.random((len(p),len(ix))),axis=1)]
   stat=q@y/st;null=(p@q.T)/st
   for j,name in enumerate(['sparse','open','interaction']):
    v=null[:,j];mu=v.mean()
    out.append([tag,o,col,name,len(t),n,len(z),z.cell.nunique(),stat[j],mu,(1+sum(v>=stat[j]-1e-10))/10000,(1+sum(abs(v-mu)>=abs(stat[j]-mu)-1e-10))/10000])
a=pd.DataFrame(out,columns='panel density trait term species exchangeable pairs cells observed expected positive_p two_sided'.split())
a['q']=false_discovery_control(a.two_sided)
a.to_csv('swap.csv',index=False)
print(a.query('density=="stems" and term=="interaction"').round(3).to_string(index=False))
