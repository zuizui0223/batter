"""FD13A: blocked transport of sample-normalized diet occurrence profiles.
Existing FD12 sources; not independent field replication or biomass/height data.
Frozen protocol 9f09bc3614214264233a45c5ee9ac2982e29a34d.
"""
import hashlib,io,zipfile,json,sys,itertools
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
DATA=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
PINS={'fd12-source-intake.zip':'30f7523c5ecc41ac00ef92155a696c88c3e120608133b5a282d5887a06cc50c5','bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4'}
checks=0; maxerr=0.
def close(a,b,tol=1e-10):
 global checks,maxerr
 a=np.asarray(a,float);b=np.asarray(b,float);assert a.shape==b.shape; e=float(np.max(np.abs(a-b))) if a.size else 0.;assert e<tol,(e,a,b);checks+=a.size;maxerr=max(maxerr,e)
def az(name):
 p=DATA/name
 with p.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==PINS[name],name
 z=zipfile.ZipFile(p);assert z.testzip() is None;return z
norm=lambda s:s.str.strip().str.lower().str.replace(r'\s+','_',regex=True)
z=az('fd12-source-intake.zip');z2=az('bat_vertical_fd_FD2.zip');za=az('global-acoustic-traits-329.zip')
for f in json.loads(z.read('receipt.json'))['records']:
 b=z.read('raw/'+f['file']);assert len(b)==f['bytes'] and hashlib.md5(b).hexdigest()==f['md5'] and hashlib.sha256(b).hexdigest()==f['sha256']
b=z2.read('results/relative_profiles_and_fd.npz');assert hashlib.sha256(b).hexdigest()=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf';a=np.load(io.BytesIO(b),allow_pickle=False);names=a['species'].tolist();q=a['q'];scenarios=a['scenario_names'].tolist();assert len(names)==245
ac=pd.read_csv(za.open('candidate_table.csv'));ac['species']=norm(ac.Species);acnames=set(ac.species)
a1=zipfile.ZipFile(io.BytesIO(z.read('raw/alberdi_publisher__41467_2020_14961_MOESM4_ESM.zip')));assert a1.testzip() is None
m=pd.read_csv(a1.open('sample.info.csv')).set_index('Sample');assert m.index.is_unique;m['species']=norm(m.Species);m['site']=m.Site;m['context']=m.Region
raw={p:pd.read_csv(a1.open(p+'.taxonomy.TSS.tsv'),sep='\t',index_col=0) for p in ['epp','zeale']};shared=sorted(set(raw['epp'].columns[:-7])&set(raw['zeale'].columns[:-7]));assert len(shared)==263
V={};
for p,d in raw.items():
 assert d.index.is_unique and d.Phylum.eq('Arthropoda').all();assert d[shared].notna().all().all() and d[shared].ge(0).all().all();close(d[shared].sum().to_numpy(),np.ones(len(shared)))
 order=d.Order.notna()&d.Order.ne('');v=d.loc[order,shared].gt(0).groupby(d.Order[order]).sum().gt(0).astype(float).T;v=v.loc[v.sum(1)>0];v=v.div(v.sum(1),axis=0);V[p]=v
common=sorted(set(V['epp'].index)&set(V['zeale'].index));m=m.loc[common];V={p:v.loc[common] for p,v in V.items()};assert len(common)==263
u=pd.read_csv(z.open('raw/andriollo__Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv'),sep=';');u=u[u.Dataset.eq('PooledStool')&u.Diet.eq('Yes')].copy();assert u.Order.notna().all() and u.Size.gt(0).all();u['species']='plecotus_'+u.Bat_species;u['site']=u.Colony;u['context']=u.Season;mp=u[['Sample_name','species','site','context']].drop_duplicates().set_index('Sample_name');assert mp.index.is_unique and len(mp)==96;vp=u.groupby(['Sample_name','Order']).size().unstack(fill_value=0).gt(0).astype(float);vp=vp.div(vp.sum(1),axis=0);vp=vp.loc[mp.index]
for v in [*V.values(),vp]:close(v.sum(1).to_numpy(),np.ones(len(v)))
# The target is the mean sample-normalized profile in a held group; not read quantity.
# All model candidates have the same held groups and same training support.
rows=[]; attrition=[]
def losses(obs,pred,samples):
 close([obs.sum(),pred.sum()],[1,1]); h=float(.5*np.sum((np.sqrt(obs)-np.sqrt(pred))**2));close([h],[1-np.sqrt(obs*pred).sum()]);tv=float(np.abs(obs-pred).sum()/2);sample=float(np.mean(.5*np.sum((np.sqrt(samples)-np.sqrt(pred))**2,axis=1)));return h,tv,sample

def execute(source,primer,meta,v,split,min_test,min_train,min_sites):
 stat={'source':source,'primer':primer,'split':split,'min_test':min_test,'min_train':min_train,'eligible':0,'total_groups':0,'too_few_test':0,'too_few_train':0,'no_other':0}
 for (site,context,species),g in meta.groupby(['site','context','species'],sort=True):
  stat['total_groups']+=1
  if len(g)<min_test:stat['too_few_test']+=1;continue
  if split in ['site','colony']: tr=meta[meta.site.ne(site)]
  elif split=='region':
   purge=set(meta.loc[meta.context.eq(context),'site']);tr=meta[meta.context.ne(context)&~meta.site.isin(purge)];assert not set(tr.site)&purge
  elif split=='season_colony':tr=meta[meta.context.ne(context)&meta.site.ne(site)]
  else:raise ValueError(split)
  assert not set(tr.index)&set(g.index) and not tr.site.eq(site).any()
  if split in ('region','season_colony'):assert not tr.context.eq(context).any()
  train=[]; ns={}
  for sp,sub in tr.groupby('species',sort=True):
   if len(sub)<min_train or sub.site.nunique()<min_sites:continue
   groups=np.stack([v.loc[sg.index].mean(0).to_numpy() for _,sg in sub.groupby(['site','context'])]);train.append((sp,groups.mean(0)));ns[sp]=len(sub)
  profiles=dict(train)
  if species not in profiles:stat['too_few_train']+=1;continue
  others=[x for s,x in train if s!=species]
  if not others:stat['no_other']+=1;continue
  S=profiles[species];N=np.mean(list(profiles.values()),axis=0);O=np.mean(others,axis=0);M=(N+S)/2; y=v.loc[g.index].to_numpy();obs=y.mean(0)
  rec={'source':source,'primer':primer,'split':split,'min_test':min_test,'min_train':min_train,'site':site,'context':context,'species':species,'test_samples':len(g),'train_samples_species':ns[species],'train_species':len(profiles)}
  for model,pred in [('N',N),('O',O),('S',S),('M',M)]:
   for metric,value in zip(['H2','TV','sample_H2'],losses(obs,pred,y)):rec[model+'_'+metric]=value
  rows.append(rec);stat['eligible']+=1
 attrition.append(stat)

for p,v in V.items():
 for split in ['site','region']:
  for n,t in [(3,5),(1,5),(5,5),(3,3)]:execute('Alberdi',p,m,v,split,n,t,2)
for split in ['colony','season_colony']:
 for n,t in [(3,5),(1,5),(5,5),(3,3)]:execute('Andriollo','pooled',mp,vp,split,n,t,1)
R=pd.DataFrame(rows);R.to_csv(OUT/'held_group_scores.csv',index=False);pd.DataFrame(attrition).to_csv(OUT/'support.csv',index=False)
keys=['source','primer','split','min_test','min_train'];summ=[];foldrows=[]
for kk,grp in R.groupby(keys):
 meta=dict(zip(keys,kk));cols=[x for x in grp if x.endswith(('_H2','_TV'))];
 if meta['split'] in ['site','colony']: f=grp.groupby('site')[cols].mean()
 else:f=grp.groupby(['context','site'])[cols].mean().groupby('context').mean()
 for ix,r in f.iterrows():foldrows.append(dict(**meta,fold=ix,**r.to_dict()))
 val=f.mean().to_dict();summ.append(dict(**meta,groups=len(grp),species=grp.species.nunique(),sites=grp.site.nunique(),folds=len(f),test_samples=int(grp.test_samples.sum()),**val,gain_H2=val['N_H2']-val['S_H2'],relative_gain=(val['N_H2']-val['S_H2'])/val['N_H2'],gain_TV=val['N_TV']-val['S_TV'],positive_folds=int((f.N_H2>f.S_H2).sum())))
S=pd.DataFrame(summ);S.to_csv(OUT/'summary.csv',index=False);pd.DataFrame(foldrows).to_csv(OUT/'held_fold_scores.csv',index=False)
# Same exact roster from both well-supported regions; q remains fixed.
sp=sorted(set(m.species)&set(names)&acnames);assert len(sp)==6; proj=[];distrows=[];profs=[]
def rao(Q,D):
 n=len(Q);joint=Q/n;w=joint.sum(0);c=joint/w;g=float(D.sum()/n**2);al=float(np.sum(w*np.einsum('ih,ij,jh->h',c,D,c)));beta=g-al;assert beta>=-1e-10
 b2=sum(w[i]*w[j]*(-.5*(c[:,i]-c[:,j])@D@(c[:,i]-c[:,j])) for i in range(len(w)) for j in range(len(w)));close([beta],[b2]);return g,max(0,beta),max(0,beta)/g if g>1e-12 else None
for primer,v in V.items():
 prof={}
 for context in ['Balkans','Iberia']:
  P=[]
  for s in sp:
   g=m[m.context.eq(context)&m.species.eq(s)];assert len(g)>=5
   pv=np.mean([v.loc[x.index].mean(0).to_numpy() for _,x in g.groupby('site')],axis=0);close([pv.sum()],[1.]);P.append(pv)
   profs.extend(dict(primer=primer,context=context,species=s,order=o,fraction=f) for o,f in zip(v.columns,pv))
  prof[context]=np.stack(P)
 X,Y=prof['Balkans'],prof['Iberia'];D=cdist(np.sqrt(X)/np.sqrt(2),np.sqrt(Y)/np.sqrt(2));TV=cdist(X,Y,'cityblock')/2;n=len(sp);off=~np.eye(n,dtype=bool)
 perm=[float(np.mean(D[np.arange(n),p])) for p in itertools.permutations(range(n))];obs=float(np.trace(D)/n);dX=cdist(np.sqrt(X)/np.sqrt(2),np.sqrt(X)/np.sqrt(2));dY=cdist(np.sqrt(Y)/np.sqrt(2),np.sqrt(Y)/np.sqrt(2));tri=np.triu_indices(n,1);rho=float(spearmanr(dX[tri],dY[tri]).statistic)
 distrows.append(dict(primer=primer,species=n,within_H=obs,between_H=float(D[off].mean()),within_TV=float(np.trace(TV)/n),between_TV=float(TV[off].mean()),exact_identity_permutation_lower_rank=float(np.mean(np.array(perm)<=obs+1e-12)),permutations=len(perm),pair_distance_rho=rho))
 idx=[names.index(s) for s in sp]
 for context,xx in prof.items():
  dd=cdist(np.sqrt(xx)/np.sqrt(2),np.sqrt(xx)/np.sqrt(2))
  for j,sc in enumerate(scenarios):
   gamma,beta,fr=rao(q[j,idx],dd);proj.append(dict(primer=primer,context=context,scenario=sc,gamma=gamma,beta=beta,fraction=fr))
pd.DataFrame(proj).to_csv(OUT/'regional_fixed_q.csv',index=False);pd.DataFrame(distrows).to_csv(OUT/'region_profile_distances.csv',index=False);pd.DataFrame(profs).to_csv(OUT/'region_profiles.csv',index=False)
receipt={'status':'COMPLETE_EXISTING_SOURCE_HELD_CONTEXT_DIAGNOSTIC_ONLY','protocol':'9f09bc3614214264233a45c5ee9ac2982e29a34d','source_pins':PINS,'support':{'Alberdi_shared_samples':len(common),'Alberdi_species':m.species.nunique(),'Alberdi_sites':m.site.nunique(),'Alberdi_regions':m.context.nunique(),'Andriollo_pooled_samples':len(mp),'Andriollo_species':mp.species.nunique(),'Andriollo_colonies':mp.site.nunique(),'Andriollo_seasons':mp.context.nunique(),'regional_projection_species':sp},'checks':checks,'max_error':maxerr,'primary':S[(S.min_test==3)&(S.min_train==5)].to_dict('records'),'region_profile_distances':distrows,'limits':['Sources reused from FD12; no independent study acquisition claimed here.','Same study/site labels and prey DNA occurrence, not independent individuals, prey biomass, preference or measured height.','Conditional on known-order positives and held-context support.','No new q fit or global diet map.']}
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
print(S[(S.min_test==3)&(S.min_train==5)][keys+['groups','species','folds','N_H2','S_H2','M_H2','relative_gain','positive_folds']].to_string(index=False));print(pd.DataFrame(distrows).to_string(index=False));print(pd.DataFrame(proj).query("scenario=='P3_reference'").to_string(index=False));print('checks',checks,maxerr)
