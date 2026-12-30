from prep import *
from scipy.linalg import block_diag,helmert
from scipy.stats import f
rng=np.random.default_rng(715)
out=[]
for label in ['main','frequency','bones','noThayatal','capture','acoustic','insects','fixed','guild_slopes','aerial','fruit','animal_glean']:
 v=pd.read_csv((label if label in ['insects','bones','aerial','fruit','animal_glean'] else 'main')+'_panel.csv').join(a[['voice_low']],on='bat')
 if label=='noThayatal':v=v[v.forest!='Thayatal']
 if label in ['capture','acoustic']:v=v[v.method==label]
 gr=v.groupby(['forest','method','foraging_group'])
 h=block_diag(*[helmert(len(j)) for _,j in gr])
 blocks=np.repeat([k[0] for k,j in gr],gr.size().values-1)
 z=h@np.eye(len(keys))[keys.get_indexer(v.bat)]
 chol=np.linalg.cholesky(.5*np.eye(len(h))+.25*z@(np.eye(len(keys))+C.mean(0))@z.T)
 w=np.linalg.solve(chol,h)
 v['short']=-np.log(v.distance)
 l=['short','ratio','mass']+(['voice_low'] if label=='frequency' else ['alloc'] if label=='bones' else [])
 u=v.drop_duplicates('bat')[l]
 s=((v[l]-u.mean())/u.std(ddof=0)).values
 d=np.c_[s[:,0]*s[:,1],s]
 if len(l)>3:d=np.c_[d,s[:,3]*s[:,1 if label=='frequency' else 0]]
 ac=v.method.eq('acoustic').values[:,None]*1.
 g=v.drop_duplicates('forest').set_index('forest')[['run','density']]
 x=((g-g.mean())/g.std(ddof=0)).loc[v.forest].values
 B=np.c_[w@d if label!='fixed' else np.linalg.solve(chol,z),w@(d*(ac-ac.mean()))]
 if label=='guild_slopes':
  for j in ['aerial','animal_glean','fruit']:
   mask=v.foraging_group.eq(j).values[:,None]
   B=np.c_[B,w@(s[:,:2]*mask),w@(s[:,:2]*mask*x[:,0,None]),w@(s[:,:2]*mask*x[:,1,None])]
 for metric,cols in [('both',[0,1]),('run',[0]),('density',[1])]:
  reduced=np.column_stack([B]+[w@(d[:,1:]*x[:,j,None]) for j in cols])
  full=np.c_[reduced,w@(d[:,0,None]*x[:,cols])]
  def proj(mat):
   U,S,_=np.linalg.svd(mat,full_matrices=False)
   return U[:,S>1e-8]
  q=proj(full);r=proj(reduced)
  df=len(h)-q.shape[1];k=q.shape[1]-r.shape[1]
  if df<3 or k!=len(cols):continue
  def calc(y):
   rss=np.sum((y-q@(q.T@y))**2,axis=0)
   rss0=np.sum((y-r@(r.T@y))**2,axis=0)
   return (rss0-rss)/rss*df/k
  y=w@v.upper_share.values
  obs=calc(y);mu=r@(r.T@y)
  residual=chol@(y-mu)
  wild=sim=0
  for _ in range(20):
   signs=rng.choice([-1,1],(len(g),250))[g.index.get_indexer(blocks)]
   wild+=np.sum(calc(mu[:,None]+np.linalg.solve(chol,residual[:,None]*signs))>=obs-1e-9)
   sim+=np.sum(calc(mu[:,None]+rng.normal(size=signs.shape)*np.std(y-mu))>=obs)
  out.append([label,metric,len(g),len(u),len(v),k,df,obs,f.sf(obs,k,df),(1+wild)/5001,(1+sim)/5001])
d=pd.DataFrame(out,columns='label metric forests species rows k df F p wild simulation'.split())
d.to_csv('bootstrap.csv',index=False)
print(d.query('metric=="both" or label=="main"').round(4).to_string(index=False))
