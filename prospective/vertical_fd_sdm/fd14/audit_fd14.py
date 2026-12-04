"""Independent direct calculations of all saved aggregates and selected raw-source forecasts."""
import hashlib,io,zipfile,json,sys
from pathlib import Path
from collections import defaultdict
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent;O=P/'results';D=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
R=pd.read_csv(O/'strict_group_scores.csv');C=pd.read_csv(O/'calibrated_group_scores.csv');S=pd.read_csv(O/'strict_summary.csv');T=pd.read_csv(O/'calibrated_summary.csv');A=pd.read_csv(O/'support.csv')
count=0;err=0.
def eq(a,b):
 global count,err
 a=np.asarray(a,float);b=np.asarray(b,float);assert a.shape==b.shape
 e=float(np.max(np.abs(a-b))) if a.size else 0;assert e<1e-10,(a,b,e);count+=a.size;err=max(e,err)
keys=['source','primer','split','min_test','min_train']
# Direct weighting with a dictionary of independent site/region strata.
def direct(g,cols,split):
 z=defaultdict(list)
 for r in g.to_dict('records'):z[(r['context'] if split in ('region','season_colony') else 'all',r['site'])].append([r[c] for c in cols])
 if split in ('region','season_colony'):
  u=defaultdict(list)
  for (ctx,site),v in z.items():u[ctx].append(np.mean(v,axis=0))
  return {k:np.mean(v,axis=0) for k,v in u.items()}
 return {site:np.mean(v,axis=0) for (_,site),v in z.items()}
for rr,ss,extra in [(R,S,[]),(C,T,['sentinel_min'])]:
 kk=keys+extra
 for k,g in rr.groupby(kk):
  mask=np.ones(len(ss),dtype=bool)
  for col,val in zip(kk,k):mask&=ss[col].eq(val)
  row=ss[mask].iloc[0];cols=[x for x in g if x.endswith(('_H2','_TV'))];v=direct(g,cols,k[2]);eq(np.mean(list(v.values()),axis=0),row[cols].to_numpy(float));eq([len(v),len(g),g.species.nunique(),g.site.nunique(),g.test_samples.sum()],[row.folds,row.groups,row.species,row.sites,row.test_samples])
  for model in (['C','C_half','K','B'] if extra else ['H','S','M']):
   base='H' if extra else 'N';gain=row[base+'_H2']-row[model+'_H2'];eq([gain,gain/row[base+'_H2'],sum(x[cols.index(base+'_H2')]>x[cols.index(model+'_H2')] for x in v.values())],[row[model+'_gain'],row[model+'_relative_gain'],row[model+'_positive_folds']])
for _,r in A.iterrows():
 g=R.copy();c=C[C.sentinel_min==5].copy()
 for k in keys:g=g[g[k]==r[k]];c=c[c[k]==r[k]]
 eq([len(g),len(c)],[r.strict,r.calibrated]);eq([r.strict+r.too_few_test+r.too_few_train],[r.groups])
# Re-extract order sets directly from positive rows, without production group/cache functions.
z=zipfile.ZipFile(D/'fd12-source-intake.zip');assert hashlib.sha256((D/'fd12-source-intake.zip').read_bytes()).hexdigest()=='30f7523c5ecc41ac00ef92155a696c88c3e120608133b5a282d5887a06cc50c5'
a=zipfile.ZipFile(io.BytesIO(z.read('raw/alberdi_publisher__41467_2020_14961_MOESM4_ESM.zip')))
m=pd.read_csv(a.open('sample.info.csv')).set_index('Sample');m['species']=m.Species.str.strip().str.lower().str.replace(r'\s+','_',regex=True);m['site']=m.Site;m['context']=m.Region
raw={p:pd.read_csv(a.open(p+'.taxonomy.TSS.tsv'),sep='\t',index_col=0) for p in ('epp','zeale')};shared=sorted(set(raw['epp'].columns[:-7])&set(raw['zeale'].columns[:-7]));data={}
for pr,t in raw.items():
 orders=sorted(set(t.Order.dropna())-{''});rows=[]
 for i in shared:
  names=set(t.loc[t[i]>0,'Order'].dropna())-{''};rows.append([1/len(names) if o in names else 0. for o in orders])
 data[('Alberdi',pr)]=(m.loc[shared],pd.DataFrame(rows,index=shared,columns=orders))
u=pd.read_csv(z.open('raw/andriollo__Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv'),sep=';');u=u[u.Dataset.eq('PooledStool')&u.Diet.eq('Yes')].copy();u['species']='plecotus_'+u.Bat_species;u['site']=u.Colony;u['context']=u.Season;mm=u[['Sample_name','species','site','context']].drop_duplicates().set_index('Sample_name');orders=sorted(u.Order.unique());sets=u.groupby('Sample_name').Order.apply(set);data[('Andriollo','pooled')]=(mm,pd.DataFrame([[1/len(sets[i]) if o in sets[i] else 0. for o in orders] for i in mm.index],index=mm.index,columns=orders))
# Independent raw sample selection and two-stage fold aggregation; recompute all primary C rows.
sel=C.query('min_test==3 and min_train==5 and sentinel_min==5 and split in ["region","season_colony"]');replayed=0
for _,r in sel.iterrows():
 m,y=data[(r.source,r.primer)];split=r.split
 def remove(m,site,ctx):
  if split=='region':return m[(m.context!=ctx)&~m.site.isin(set(m[m.context==ctx].site))]
  return m[(m.context!=ctx)&(m.site!=site)]
 def profile(m):
  out={}
  for s,g in m.groupby('species'):
   if len(g)<5 or g.site.nunique()<(2 if split=='region' else 1):continue
   out[s]=np.mean([y.loc[t.index].to_numpy().mean(0) for _,t in g.groupby(['site','context'])],axis=0)
  return out
 def h2(x,y):return sum((np.sqrt(x)-np.sqrt(y))**2)/2
 tr=remove(m,r.site,r.context);test=m[(m.site==r.site)&(m.context==r.context)&(m.species==r.species)];assert len(test)==r.test_samples
 P0=profile(tr);N=np.mean(list(P0.values()),axis=0);S0=P0[r.species];a0=r.shrink;H=(1-a0)*N+a0*S0;obs=y.loc[test.index].to_numpy().mean(0)
 for k,v in [('N',N),('S',S0),('M',(N+S0)/2),('H',H)]:eq([h2(obs,v)],[r[k+'_H2']])
 cs=m[(m.context==r.context)&(m.species!=r.species)];
 if split=='season_colony':cs=cs[cs.site!=r.site]
 sent={s:np.mean([y.loc[t.index].to_numpy().mean(0) for _,t in g.groupby(['site','context'])],axis=0) for s,g in cs.groupby('species') if s in P0 and len(g)>=5};assert len(sent)==r.sentinel_species and set(sent)==set(r.sentinels.split(';'))
 K=np.mean(list(sent.values()),axis=0);eq([h2(obs,K),h2(obs,(K+H)/2)],[r.K_H2,r.B_H2]);d=np.mean([np.sqrt(v)-np.sqrt((1-a0)*N+a0*P0[s]) for s,v in sent.items()],axis=0)
 for k,lam in [('C',1),('C_half',.5)]:
  pred=np.maximum(np.sqrt(H)+lam*d,0)**2;pred=pred/pred.sum() if pred.sum()>0 else H;eq([h2(obs,pred),np.abs(obs-pred).sum()/2],[r[k+'_H2'],r[k+'_TV']])
 # Recompute nested selection for first group per distinct outer training context (site-specific in season split).
 if replayed==0 or not any(x== (r.source,r.primer,r.context,r.site if split=='season_colony' else '') for x in globals().get('seen',[])):
  if 'seen' not in globals():seen=[]
  seen.append((r.source,r.primer,r.context,r.site if split=='season_colony' else ''));inner=[]
  for (site,ctx,sp),g in tr.groupby(['site','context','species']):
   if len(g)<3:continue
   ip=profile(remove(tr,site,ctx))
   if sp not in ip or len(ip)<2:continue
   nn=np.mean(list(ip.values()),axis=0);oo=y.loc[g.index].to_numpy().mean(0);inner.append(dict(site=site,context=ctx,**{str(i):h2(oo,(1-w)*nn+w*ip[sp]) for i,w in enumerate([0,.25,.5,.75,1])}))
  f=direct(pd.DataFrame(inner),list('01234'),split);a1=[0,.25,.5,.75,1][int(np.argmin(np.mean(list(f.values()),axis=0)+np.arange(5)*1e-14))] if len(f)>=2 else .5;eq([a1,len(f),len(inner)],[a0,r.inner_folds,r.inner_groups])
 replayed+=1
receipt={'status':'PASS_NUMERICAL_REPLAY_NOT_INDEPENDENT_FIELD_VALIDATION','checks':count,'max_error':err,'primary_conditional_groups_replayed':replayed,'nested_selection_replays':len(seen)};(O/'audit.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt)
