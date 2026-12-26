"""Sensitivity to conventional wing traits, same matched direct measurements."""
from pathlib import Path
P=Path(__file__).resolve().parent
# Load methods and data without running the main model grid.
# Definitions before model loop include source pairing; the artifacts are regenerated identically.
exec(compile((P/'run.py').read_text().split('coverage=[];coef=[];cv=[]')[0],str(P/'run.py'),'exec'))
O=Path(__file__).resolve().parent
trait=ms['direct'].assign(ar=np.log(T.aspect_ratio),wl=np.log(T.wing_loading_N_m2))
g=a[a.method=='capture'].join(trait,on='key');g=g[g.family=='Phyllostomidae'].dropna(subset=['ar','wl'])
h=prep(g);terms=['fa','mass','ar','wl']
models={'size_wing':terms,'size_wing_ratio':terms+['ratio'],'size_wing_joint':terms+['d3','d5'],'ratio_only':['ratio']}
co=[];cv=[]
for name,terms in models.items():
 for t,b,lo,hi in pv(h,terms,name):co.append(['forest_cluster',name,t,len(h),h.forest.nunique(),h.key.nunique(),b,lo,hi])
 if name in ['size_wing_ratio','size_wing_joint']:
  rr,hh=phyfit(h,terms)
  for t,b,lo,hi in rr:co.append(['phylo_reml',name,t,len(hh),hh.forest.nunique(),hh.key.nunique(),b,lo,hi])
for mode in ['forest','forest_genus']:
 for f in sorted(h.forest.unique()):
  v=h[h.forest==f].reset_index(drop=True);train=h[h.forest!=f]
  if mode=='forest_genus':train=train[~train.genus.isin(v.genus)]
  train=prep(train)
  if train.forest.nunique()<2:continue
  Y=rank(v)
  for name,terms in models.items():
   if np.linalg.matrix_rank(mat(train,terms))<len(terms):continue
   pred=mat(v,terms)@reg(train,terms)
   cv.append([mode,f,name,len(v),np.mean((Y-pred)**2)])
pd.DataFrame(co,columns=['method','model','term','rows','forests','species','beta_10pct','lo','hi']).to_csv(O/'wing_geometry_effects.csv',index=False)
pd.DataFrame(cv,columns=['holdout','held','model','n','mse']).to_csv(O/'wing_geometry_holdout.csv',index=False)
