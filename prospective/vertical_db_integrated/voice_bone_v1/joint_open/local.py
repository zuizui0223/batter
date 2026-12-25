from joint import *
R=lambda n:pd.read_csv(src(pathlib.Path('../canopy_open_v2/inputs/'+n+'.csv')))
AB=R('apennines_bats'); AP=R('apennines_plots').set_index('plot')
mp={'Barbastella barbastellus':'barbastella_barbastellus','Eptesicus serotinus':'eptesicus_serotinus','Hypsugo savii':'hypsugo_savii','Myotis cf bechsteinii':'myotis_bechsteinii','Myotis cf mystacinus':'myotis_mystacinus','Myotis crypticus':'myotis_nattereri','Myotis myotis/blythii':'myotis_myotis','Nyctalus leisleri':'nyctalus_leisleri','Nyctalus noctula':'nyctalus_noctula','Pipistrellus kuhlii/nathusii':'pipistrellus_kuhlii','Pipistrellus pipistrellus':'pipistrellus_pipistrellus','Pipistrellus pygmaeus':'pipistrellus_pygmaeus','Plecotus cf auritus':'plecotus_auritus','Plecotus cf austriacus':'plecotus_austriacus','Tadarida teniotis':'tadarida_teniotis'}
AB['k']=AB.taxon_original.map(mp)
AB=AB.dropna(subset=['k'])
TA=T.copy()
TA.loc['pipistrellus_kuhlii']=T.loc[['pipistrellus_kuhlii','pipistrellus_nathusii']].mean()
KP=R('kilimanjaro_plots').set_index('plot')
KT=R('kilimanjaro_traits').set_index('Sonotype')
KT['lb']=-np.log(KT.band_khz)
for k,f in zip(KT.taxon_key,KT.family):fams[k]=f
YK=R('kilimanjaro_bats').pivot(index='Sonotype',columns='plot',values='activity')
c=pd.read_csv(src(pathlib.Path('../canopy_gap_v1/inputs/cells.csv')))
parts=[]
def add(l,a,t):
 u=t.reindex(a.dropna().index)[['lr','lb']].dropna().copy()
 u['response']=a
 u['region']=l
 if l.startswith('Kili'):u.index=KT.taxon_key[u.index]
 parts.append(u.rename_axis('species').reset_index())
for l,g in c[c.height=='low'].groupby('forest'):
 h=g.groupby(['taxon_key','structure'])[['count','nights']].sum()
 v=(h['count']/h.nights).unstack()
 add(l,(v.gap/(v.gap+v.closed))[h['count'].unstack().sum(axis=1)>=5],T)
Y=AB.assign(n=AB.ground+AB.canopy).pivot(index='k',columns='plot',values='n')
add('Italy',Y[Y.sum(axis=1)>=5].rank(axis=1).corrwith(AP.open.rank(),axis=1),TA)
for name,hab in [('Kili_mixed','mai sav sun cof hom gra flm'),('Kili_forest','flm foc fod fpd fpo fer')]:
 a=KP[KP.habitat.isin(hab.split())]
 W=YK[a.index]
 B=null_space(np.c_[np.ones(len(a)),a.elev.rank()].T).T
 x=B@(-a.cClosure).rank().values
 M=W.rank(axis=1).values@B.T
 add(name,pd.Series(M@x/(np.linalg.norm(M,axis=1)*np.linalg.norm(x)),index=W.index)[W.sum(axis=1)>=5],KT)
w=pd.concat(parts,ignore_index=True)
w.to_csv(H/'local_species.csv',index=False)
for drop in ['none','Aargau','Belarus','Italy','Kili_mixed','forest_substitution','Europe_mass','Europe_mass_unambiguous']:
 a=w[~w.region.isin([drop,'Kili_mixed' if drop=='forest_substitution' else 'Kili_forest'])].copy()
 ts=['lr','lb']; nm=['digit','narrow']
 if drop.startswith('Europe'):
  a=a[a.region!='Kili_mixed'].copy()
  if drop.endswith('unambiguous'):a=a[~((a.region=='Italy')&a.species.isin([v for k,v in mp.items() if '/' in k or 'cf ' in k or 'crypticus' in k]))]
  a['mass']=a.species.map(T.mass); ts+=['mass']; nm+=['mass']
 X=a.groupby('region')[ts+['response']].transform(lambda v:z(v.rank())).values
 Q=null_space(dm(a.region).T).T
 S=dm(a.species); A=Q@S
 b,C=reml(Q@X[:,:-1],Q@X[:,-1],[A@A.T,A@cov_of(sorted(a.species.unique()))@A.T])
 save('horizontal',drop,b,C,S.shape[1]-len(ts)-1,nm,dict(regions=a.region.nunique(),species=S.shape[1],records=len(a)))
# Conditional upper share. Weighted by recorded activity, with species and sampling-unit fixed effects.
for l in ['Italy','Belarus']:
 if l=='Italy':
  a=AB.copy(); a['open']=a['plot'].map(z(AP.open));a['unit']=a['plot']; tr=TA
 else:
  h=c[(c.forest==l)&(c.height!='mid')].copy()
  h['rate']=h['count']/h.nights
  a=h.pivot(index=['plot','structure','taxon_key'],columns='height',values='rate').reset_index().rename(columns={'high':'canopy','low':'ground','taxon_key':'k'})
  a['open']=(a.structure=='gap').astype(float)-.5;a['unit']=a['plot']+a.structure;tr=T
  a=a[a.k.isin(h.groupby('taxon_key')['count'].sum().loc[lambda x:x>=5].index)]
 a=a.join(tr[cols],on='k').dropna(subset=cols)
 a['n']=a.canopy+a.ground
 a=a[a.n>0]
 if l=='Italy':a=a[a.groupby('k').n.transform('sum')>=5]
 for mode in ['activity','equal_cell']:
  wt=np.sqrt(a.n.values if mode=='activity' else np.ones(len(a)))
  Q=null_space((np.c_[dm(a.k),dm(a.unit)]*wt[:,None]).T).T*wt
  y=Q@(a.canopy/a.n).values
  Z=a.drop_duplicates('k').set_index('k')[cols].apply(z).loc[a.k].values
  F=dm(a['plot']);o=a.open.values
  O=np.array(list(itertools.product([1.,-1.],repeat=F.shape[1]))) if l=='Belarus' else None
  if l=='Italy':
   oo=np.linalg.lstsq(F,o,rcond=None)[0]
   O=np.stack([oo]+[rng.permutation(oo) for _ in range(9999)])
  else: F=F*o[:,None]
  M=(np.array([Q@(F*v[:,None]) for v in Z.T])@O.T).transpose(2,1,0)
  inv=np.linalg.pinv(M)
  vals=inv@y
  err=y-np.einsum('ijk,ik->ij',M,vals)
  stat=np.abs(vals)/np.sqrt((inv**2).sum(2)*(err**2).sum(1)[:,None])
  for j,t in enumerate(['digit:open','narrow:open','mass:open']):
   rows.append(dict(group=l,model=mode,term=t,b=vals[0,j],p=(stat[:,j]>=stat[0,j]-1e-9).mean(),species=a.k.nunique(),records=len(a),plots=F.shape[1],df=len(y)-3))
pd.DataFrame(rows).to_csv(H/'local_effects.csv',index=False)
checks=[]
for scenario,excluded in [('mixed','Kili_forest'),('forest','Kili_mixed')]:
 a=w[w.region!=excluded].copy()
 X=a.groupby('region')[['lr','lb','response']].transform(lambda v:z(v.rank())).values
 for l in a.region.unique():
  hold=(a.region==l).values
  for novel in [False,True]:
   train=~hold
   if novel:train=train&~a.species.isin(a.species[hold]).values
   result=[scenario,l,novel,sum(train),sum(hold)]
   for indices in [[0],[1],[0,1]]:
    xx=X[:,indices]
    b=np.linalg.lstsq(xx[train],X[train,2],rcond=None)[0]
    result.append(np.mean((X[hold,2]-xx[hold]@b)**2))
   checks.append(result)
pd.DataFrame(checks,columns=['scenario','held','exclude_shared','train','test','digit_mse','narrow_mse','joint_mse']).to_csv(H/'holdout.csv',index=False)
