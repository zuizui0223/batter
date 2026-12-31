import numpy as np,pandas as pd
from scipy.linalg import block_diag,helmert
from scipy.stats import f
p=pd.read_csv('../echo_wing_response_v1/main_panel.csv')
g=['forest','method','foraging_group'];key=['forest','method','bat']
raw=pd.read_csv('../forest_wing_segments_v2/community.csv')
p=p.merge(raw[key+['n']],on=key,validate='1:1').sort_values(g+['bat'])
e=pd.read_csv('../echo_fragmentation_v1/profiles.csv').query('valid')
tr=np.load('../gleaner_traits_v1/trees.npz');keys=pd.Index(tr['keys']);C=tr['C'];C=(C/C[:,0,0][:,None,None]).mean(0)
p['short']=-np.log(p.distance)
assert len(p)==222 and p.n.notna().all()
T='Thayatal';res=[];pred=[];perf=[]
def run(name,d,profile='main',metrics=('run','density'),cv=False):
 v=d.drop(columns=['density','run','shots']).merge(e[e.label==profile],on='forest').sort_values(g+['bat'])
 v=v[v.groupby(g).bat.transform('size')>=2].reset_index(drop=True)
 v['open']=(v.lo_run+v.hi_run)/2;v['mean_density']=(v.lo_density+v.hi_density)/2
 v['product']=v.open*v.run
 G=v.groupby(g);H=block_diag(*[helmert(len(j)) for _,j in G])
 z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
 V=.5*np.eye(len(H))+.25*z@(np.eye(len(keys))+C)@z.T
 sites=np.repeat([k[0] for k,_ in G],G.size().values-1)
 y=H@v.upper_share.values
 for site in (['']+list(v.forest.unique()) if cv else ['']):
  train=sites!=site;test=~train
  a=v[v.forest!=site]
  nm=['short','ratio','mass'];u=a.drop_duplicates('bat')[nm]
  x=((v[nm]-u.mean())/u.std(ddof=0)).values
  D=np.c_[x[:,0]*x[:,1],x]
  B=np.c_[D,D*(v.method=='acoustic').values[:,None]]
  q=list(metrics);F=a.drop_duplicates('forest')[q]
  s=((v[q]-F.mean())/F.std(ddof=0)).values
  full=np.column_stack([B]+[D*c[:,None] for c in s.T])
  base=np.delete(full,8+4*np.arange(len(q)),axis=1)
  W=np.linalg.inv(np.linalg.cholesky(V[np.ix_(train,train)]))
  fits=[];rss=[]
  for design in [base,full]:
   A=W@(H@design)[train]
   b=np.linalg.lstsq(A,W@y[train],rcond=None)[0]
   df=len(A)-np.linalg.matrix_rank(A);r=y-H@design@b;rss.append(np.sum((W@r[train])**2))
   if site:
    err=r[test];err2=err-V[np.ix_(test,train)]@W.T@W@r[train]
    fits.append([H[test].T@err,H[test].T@err2])
  k=len(q);stat=(rss[0]/rss[1]-1)*df/k
  res.append([name,site,len(F),len(u),len(a),1-rss[1]/rss[0],stat,df,f.sf(stat,k,df),*list(b[8::4])+[np.nan]*(3-k)])
  if not site:continue
  ix=v.forest==site
  for j,method in enumerate(['traits','phylo']):
   o=(H[test].T@y[test])[ix];a0=fits[0][j][ix];a1=fits[1][j][ix]
   perf.append([name,site,method,len(o),np.mean(a0**2),np.mean(a1**2),np.mean(a0**2-a1**2)])
   if name in ["main","shrink10","minus_N","unshared"]:
    for row,obs,p0,p1 in zip(v[ix].itertuples(),o,o-a0,o-a1):pred.append([name,site,method,row.method,row.foraging_group,row.bat,row.n,row.upper_share,obs,p0,p1])
def save():
 pd.DataFrame(res,columns='case held forests species rows partial_R2 F df p beta1 beta2 beta3'.split()).to_csv('tests.csv',index=False)
 pd.DataFrame(perf,columns='case forest method n mse0 mse1 gain'.split()).to_csv('cv.csv',index=False)
 pd.DataFrame(pred,columns='case forest predictor method guild bat n upper observed base full'.split()).to_csv('predictions.csv',index=False)
run('main',p,cv=True)
assert np.isclose(res[0][5],.056802408056440434)
save()
for j in p[p.forest==T].itertuples():run('minus_'+j.bat,p[(p.forest!=T)|(p.bat!=j.bat)])
for j in ['aerial','animal_glean']:run('minus_'+j,p[(p.forest!=T)|(p.foraging_group!=j)])
for cut in [6,10,20]:
 run('local'+str(cut),p[(p.forest!=T)|(p.n>=cut)])
 run('global'+str(cut),p[p.n>=cut],cv=True)
for label in ['capture','acoustic']:run(label,p[p.method==label])
for label in ['Aargau','Bavarian','Thayatal']:run('minus_'+label,p[p.forest!=label])
run('minus_Europe',p[~p.forest.isin(['Aargau','Bavarian','Thayatal'])])
save()
for name,cols in [('open',['open']),('mean_density',['mean_density']),('run',['run']),('density',['density']),('both_open',['run','density','open']),('interaction',['run','open','product'])]:
 run(name,p,metrics=cols,cv=True)
for prof in ['ten','fifteen','wide','hq','days','mid']:run(prof,p,profile=prof,cv=True)
save()
N='nyctalus_leisleri'
run('minus_N',p[p.bat!=N],cv=True)
run('no_T',p[p.forest!=T],cv=True)
run('no_Amana',p[p.forest!='Amana'],cv=True)
run('neither',p[~p.forest.isin([T,'Amana'])],cv=True)
run('nonEU',p[~p.forest.isin([T,'Bavarian','Aargau'])],cv=True)
for k in [2,5,10,20]:
 v=p.copy()
 # Each survey-guild's unweighted mean is the shrinkage target, separately in each test block.
 v.upper_share=(v.upper_share*v.n+k*v.groupby(g).upper_share.transform('mean'))/(v.n+k)
 run('shrink'+str(k),v,cv=True)
run('unshared',p[(p.forest==T)|(~p.bat.isin(p[p.forest==T].bat))],cv=True)
save()
