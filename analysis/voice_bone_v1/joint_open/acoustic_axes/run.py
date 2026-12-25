"""Joint association of three echolocation traits, v1.2. Exploratory."""
import pathlib,sys,ast
OUT=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
from v12_sensitivity import *
OUT=pathlib.Path(__file__).resolve().parent
from scipy.stats import rankdata
from scipy.linalg import null_space
terms=['lr','lb','peak','duration','mass']
T=t.copy()
T['peak']=-np.log(T.peak_frequency_khz)
T['duration']=np.log(T.call_duration_ms)
# Taxon keys for old acoustic records and covariance.
name=read('species_names').dropna(subset=['name_in_source','accepted_key'])
name=name[name.groupby('name_in_source').accepted_key.transform('nunique')==1].drop_duplicates('name_in_source').set_index('name_in_source').accepted_key
lookup=lambda k:name.get(k,k) if k not in T.index else k
data=dedup(a[~a.hdc])
for k in ['peak','duration']:data[k]=data.accepted_key.map(T[k])
rec=data[(data.method=='acoustic')&(data.diet_invertebrate_pct>=90)]
ph=data[(data.method=='capture')&(data.fam=='Phyllostomidae')]
rows=[]; predictors=[]; cv=[]; coverage=[]
def prepare(d,ts,subset=3,local=False):
 d=d.dropna(subset=ts+['q']).copy()
 d=d[d.groupby('panel_id').taxon_key.transform('size')>=subset].sort_values(['panel_id','taxon_key'])
 if local:d['y']=d.groupby('panel_id').q.transform(lambda x:z(x.rank()))
 else:
  n=d.groupby('panel_id').taxon_key.transform('size')
  d['y']=(d.groupby('panel_id').q.rank()-1)/(n-1)-.5
 return d
def design(d,ts,local=False,guild=False):
 if local: X=d.groupby('panel_id')[ts].transform(lambda x:z(x.rank())).values
 else:
  u=d.drop_duplicates('taxon_key')[ts]
  X=((d[ts]-u.mean())/u.std()).values
 if guild:
  G=dm(d.guild.fillna('unknown'))[:,1:]
  X=np.c_[X,G]
 return X
def model(d,label,ts=terms,local=False,guild=False,subset=3,record=True,track=True):
 d=prepare(d,ts,subset,local)
 X=design(d,ts,local,guild);Q=null_space(dm(d.panel_id).T).T
 S=dm(d.taxon_key);F=dm(d.landscape_id);A=Q@S
 Y=Q@d.y.values
 XX=Q@X
 valid=np.linalg.matrix_rank(XX)==XX.shape[1] and len(Y)>XX.shape[1] and S.shape[1]>len(ts)+1
 if track: coverage.append([label,d.landscape_id.nunique(),S.shape[1],len(d),len(Y),XX.shape[1],valid])
 if not valid:return
 U=[A@cov_of(sorted(d.taxon_key.unique()))@A.T,A@A.T]
 if not local:
  for j in range(len(ts)-1):
   h=Q@(F*X[:,j,None]);U.append(h@h.T)
 b,C=reml(XX,Y,U)
 info=dict(forests=d.landscape_id.nunique(),species=S.shape[1],records=len(d))
 df=min(info['species']-XX.shape[1],info['forests']-1) if not local else info['species']-XX.shape[1]-1
 if df<=0:return
 if record:
  for j,k in enumerate(ts):
   se=np.sqrt(C[j,j]);p=2*tdist.sf(abs(b[j]/se),df)
   rows.append(dict(model=label,term=k,b=b[j],lo=b[j]-tdist.ppf(.975,df)*se,hi=b[j]+tdist.ppf(.975,df)*se,p=p,df=df,**info))
  X1=XX[:,:len(ts)]
  R=np.corrcoef(X1.T)
  for j,k in enumerate(ts):predictors.append([label,k,np.linalg.pinv(R)[j,j],*R[j]])
 return d,b
def predict(d,label,local=False):
 # Fixed-effect OLS transfer, using within-panel relative ranks and same rows for all models.
 d=prepare(d,terms,5 if local else 3,local)
 for f in sorted(d.landscape_id.unique()):
  h=d[d.landscape_id!=f];v=d[d.landscape_id==f]
  if h.taxon_key.nunique()<=len(terms):continue
  if local:
   X=design(h,terms,True);V=design(v,terms,True)
  else:
   u=h.drop_duplicates('taxon_key')[terms]
   X=((h[terms]-u.mean())/u.std()).values;V=((v[terms]-u.mean())/u.std()).values
  Q=null_space(dm(h.panel_id).T).T;P=null_space(dm(v.panel_id).T).T
  # Forest-balanced training, no use of held responses to fit coefficients.
  N=h.groupby('panel_id').taxon_key.transform('size').values
  w=1/np.sqrt(N*h.landscape_id.map(h[['landscape_id','panel_id']].drop_duplicates().landscape_id.value_counts()).values)
  X=pd.DataFrame(X).groupby(h.panel_id.reset_index(drop=True)).transform(lambda q:q-q.mean()).values
  y=h.y.values-h.groupby('panel_id').y.transform('mean').values
  V=pd.DataFrame(V).groupby(v.panel_id.reset_index(drop=True)).transform(lambda q:q-q.mean()).values
  yy=v.y.values-v.groupby('panel_id').y.transform('mean').values
  for key,J in [('all',list(range(5))),('bone_mass',[0,4])]+[('bone_mass_plus_'+terms[j],[0,4,j]) for j in [1,2,3]]+[('without_'+terms[j],[i for i in range(5) if i!=j]) for j in [1,2,3]]:
   M=X[:,J]*w[:,None]
   if np.linalg.matrix_rank(M)<len(J):continue
   b=np.linalg.lstsq(M,y*w,rcond=None)[0]
   err=(yy-V[:,J]@b)**2
   cv.append([label,f,key,float(pd.Series(err).groupby(v.panel_id.reset_index(drop=True)).mean().mean()),len(v)])
# Main rank and same-data sensitivity
for l,d in [('recording',rec),('phyllostomid_capture',ph)]:
 model(d,l)
 model(d,l+'_guild',guild=True)
 predict(d,l)
 for f in sorted(prepare(d,terms).landscape_id.unique()):
  model(d[d.landscape_id!=f],l+'_omit_'+f,track=False)
q=prepare(rec,terms)
EB=pd.read_csv(HERE.parent/'new_sources_v1/inputs/eurobatrait.csv')
for oldcol,newcol in [('call_bandwidth_khz','lb'),('peak_frequency_khz','peak')]:
 z0=-np.log(EB[EB.trait==oldcol].groupby('accepted_key').value.median())
 rec[newcol+'_alt']=rec.accepted_key.map(z0).fillna(rec[newcol])
model(rec.assign(lb=rec.lb_alt,peak=rec.peak_alt),'recording_EuroBaTrait_first')
model(q.assign(q=q.set_index(['panel_id','accepted_key']).index.map(a.set_index(['panel_id','accepted_key']).q)), 'recording_original_counts')
# Direct local response, keeping data from the three European studies.
R=lambda n:pd.read_csv(HERE.parent/('canopy_open_v2/inputs/'+n+'.csv'))
AB=R('apennines_bats');AP=R('apennines_plots').set_index('plot')
mp=next(ast.literal_eval(n.value) for n in ast.parse((OUT.parent/'local.py').read_text()).body if isinstance(n,ast.Assign) and any(isinstance(k,ast.Name) and k.id=='mp' for k in n.targets))
AB['taxon_key']=AB.taxon_original.map(mp);AB=AB.dropna(subset=['taxon_key'])
AB['ambig']=AB.taxon_original.str.contains('cf |/|crypticus')
TA=T.reindex([lookup(k) for k in mp.values()])[terms];TA.index=list(mp.values())
TA.loc['pipistrellus_kuhlii']=T.loc[[lookup('pipistrellus_kuhlii'),lookup('pipistrellus_nathusii')],terms].mean()
c=pd.read_csv(HERE.parent/'canopy_gap_v1/inputs/cells.csv')
parts=[]
def add(region,y,tr,keys=None):
 d=tr.reindex(y.dropna().index).copy()
 d['q']=y;d['landscape_id']=region;d['panel_id']=region
 d['taxon_key']=d.index if keys is None else keys.reindex(d.index).values
 parts.append(d.reset_index(drop=True))
for f,g in c[c.height=='low'].groupby('forest'):
 h=g.groupby(['taxon_key','structure'])[['count','nights']].sum()
 v=(h['count']/h.nights).unstack()
 k=v.index;tr=T.reindex([lookup(s) for s in k])[terms];tr.index=k
 add(f,(v.gap/(v.gap+v.closed))[h['count'].unstack().sum(axis=1)>=5],tr)
Y=AB.assign(n=AB.ground+AB.canopy).pivot(index='taxon_key',columns='plot',values='n')
add('Italy',Y[Y.sum(axis=1)>=5].rank(axis=1).corrwith(AP.open.rank(),axis=1),TA)
KP=R('kilimanjaro_plots').set_index('plot');KT=R('kilimanjaro_traits').set_index('Sonotype')
YK=R('kilimanjaro_bats').pivot(index='Sonotype',columns='plot',values='activity')
TK=T.reindex([lookup(s) for s in KT.taxon_key])[terms];TK.index=KT.index
TK['lr']=KT.lr;TK['lb']=-np.log(KT.band_khz);TK['peak']=-np.log(KT.peak_khz)
for k,f in zip(KT.taxon_key,KT.family):fams[k]=f
for scenario,hab in [('Kili_mixed','mai sav sun cof hom gra flm'),('Kili_forest','flm foc fod fpd fpo fer')]:
 p=KP[KP.habitat.isin(hab.split())];W=YK[p.index]
 B=null_space(np.c_[np.ones(len(p)),p.elev.rank()].T).T;x=B@(-p.cClosure).rank().values;M=W.rank(axis=1).values@B.T
 add(scenario,pd.Series(M@x/(np.linalg.norm(M,axis=1)*np.linalg.norm(x)),index=W.index)[W.sum(axis=1)>=5],TK,KT.taxon_key)
w=pd.concat(parts,ignore_index=True)
w.to_csv(OUT/'local_inputs.csv',index=False)
# Kili has few fully matched sonotypes; report coverage, then include in explicitly labelled sensitivities.
eu=w[~w.landscape_id.str.startswith('Kili')]
model(eu,'openness_Europe',local=True,subset=5);predict(eu,'openness_Europe',local=True)
eu_alt=eu.copy()
for col,key in [('call_bandwidth_khz','lb'),('peak_frequency_khz','peak')]:
 vv=-np.log(EB[EB.trait==col].groupby('accepted_key').value.median())
 v=eu_alt.taxon_key.map(lookup).map(vv)
 # Italy's aggregated pipistrelles retain their averaged traits.
 v=v.mask((eu_alt.landscape_id=='Italy')&(eu_alt.taxon_key=='pipistrellus_kuhlii'))
 eu_alt[key]=v.fillna(eu_alt[key])
model(eu_alt,'openness_EuroBaTrait_first',local=True,subset=5)
for f in eu.landscape_id.unique():model(eu[eu.landscape_id!=f],'openness_omit_'+f,local=True,subset=5)
ambig=set(AB.loc[AB.ambig,'taxon_key'])
model(eu[~((eu.landscape_id=='Italy')&eu.taxon_key.isin(ambig))],'openness_no_ambiguous_Italy',local=True,subset=5)
for k in ['Kili_mixed','Kili_forest']:
 model(w[~w.landscape_id.isin([{'Kili_mixed':'Kili_forest','Kili_forest':'Kili_mixed'}[k]])],'openness_'+k,local=True,subset=3)
# Conditional vertical response to local openness. Species and plot-condition fixed effects.
shift=[]
for region in ['Italy','Belarus']:
 if region=='Italy':
  g=AB.rename(columns={'taxon_key':'k'}).copy();g['open']=g['plot'].map(z(AP.open));g['unit']=g['plot'];tr=TA
 else:
  h=c[(c.forest==region)&(c.height!='mid')].copy();h['rate']=h['count']/h.nights
  g=h.pivot(index=['plot','structure','taxon_key'],columns='height',values='rate').reset_index().rename(columns={'high':'canopy','low':'ground','taxon_key':'k'})
  g['open']=(g.structure=='gap').astype(float)-.5;g['unit']=g['plot']+g.structure
  k=g.k.unique();tr=T.reindex([lookup(s) for s in k])[terms];tr.index=k
  g=g[g.k.isin(h.groupby('taxon_key')['count'].sum().loc[lambda x:x>=5].index)]
 g=g.join(tr[terms],on='k').dropna(subset=terms);g['n']=g.canopy+g.ground;g=g[g.n>0]
 if region=='Italy':g=g[g.groupby('k').n.transform('sum')>=5]
 for mode in ['activity','equal_cell']:
  wt=np.sqrt(g.n.values if mode=='activity' else np.ones(len(g)))
  Q=null_space((np.c_[dm(g.k),dm(g.unit)]*wt[:,None]).T).T*wt
  y=Q@(g.canopy/g.n).values
  Z=g.drop_duplicates('k').set_index('k')[terms].apply(z).loc[g.k].values
  F=dm(g['plot']);op=g.open.values
  if region=='Italy':
   oo=np.linalg.lstsq(F,op,rcond=None)[0];O=np.stack([oo]+[rng.permutation(oo) for _ in range(9999)])
  else:
   O=np.array(list(itertools.product([1.,-1.],repeat=F.shape[1])));F=F*op[:,None]
  M=(np.array([Q@(F*v[:,None]) for v in Z.T])@O.T).transpose(2,1,0)
  if np.linalg.matrix_rank(M[0])<len(terms):continue
  inv=np.linalg.pinv(M);vals=inv@y;err=y-np.einsum('ijk,ik->ij',M,vals)
  stat=np.abs(vals)/np.sqrt((inv**2).sum(2)*(err**2).sum(1)[:,None])
  for j,k in enumerate(terms):shift.append([region,mode,k,vals[0,j],(stat[:,j]>=stat[0,j]-1e-9).mean(),g.k.nunique(),F.shape[1],len(y)-len(terms)])
pd.DataFrame(shift,columns=['region','weight','term','b','p','species','plots','residual_df']).to_csv(OUT/'local_shift.csv',index=False)
# Holm across the six focal tests, leaving sensitivities unadjusted
r=pd.DataFrame(rows)
mask=r.model.isin(['recording','openness_Europe'])&r.term.isin(['lb','peak','duration'])
p=r.loc[mask,'p'].sort_values();r.loc[p.index,'holm6']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(6,6-len(p),-1)))
r.to_csv(OUT/'effects.csv',index=False)
pd.DataFrame(coverage,columns=['model','forests','species','records','contrasts','parameters','estimable']).to_csv(OUT/'coverage.csv',index=False)
pd.DataFrame(predictors,columns=['model','term','vif']+terms).to_csv(OUT/'collinearity.csv',index=False)
pd.DataFrame(cv,columns=['model','held','variant','mse','rows']).to_csv(OUT/'holdout.csv',index=False)
