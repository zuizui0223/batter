"""FD13B source-specific context and coverage diagnostics; no diet-to-height fit.
Frozen rules 615f4a73238ea52bc12a3dd2c1177f5e895b1c43; count file support is required for primary seasonal score.
"""
from pathlib import Path
import hashlib,io,zipfile,sys,json,re,itertools
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
DATA=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data');ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
checks=0;maxerr=0.
def check(a,b,tol=1e-10):
 global checks,maxerr
 a=np.asarray(a,float);b=np.asarray(b,float);assert a.shape==b.shape;err=float(np.max(np.abs(a-b))) if a.size else 0.;assert err<=tol,err;checks+=a.size;maxerr=max(maxerr,err)
def openzip(name,sha=None):
 p=DATA/name
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 if sha:assert h==sha,(name,h)
 z=zipfile.ZipFile(p);assert z.testzip() is None;return z,h
norm=lambda s: re.sub(r'\s+','_',str(s).strip().lower())
def binomial(s):return bool(re.fullmatch(r'[A-Z][a-z]+ [a-z][a-z-]+',str(s).strip()))
z,zh=openzip('fd13-source-intake.zip','9c6a5f1ddaa5859a984972ba6b1d706a725e6e9bf5d6cc289a49bf28c3948eae');rr=json.loads(z.read('receipt.json'));assert len(rr['records'])==9 and not rr['errors']
for f in rr['records']:
 b=z.read('raw/'+f['file']);assert len(b)==f['bytes'] and hashlib.md5(b).hexdigest()==f['md5'] and hashlib.sha256(b).hexdigest()==f['sha256']
z2,_=openzip('bat_vertical_fd_FD2.zip','82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8');q0=z2.read('results/relative_profiles_and_fd.npz');assert hashlib.sha256(q0).hexdigest()=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf';qz=np.load(io.BytesIO(q0),allow_pickle=False);atlas=set(qz['species']);za,_=openzip('global-acoustic-traits-329.zip','81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4');ac=set(pd.read_csv(za.open('candidate_table.csv')).Species.map(norm));atlasac=atlas&ac
# Madagascar A4.2: no inferred seasonal denominators; literal published profiles.
a=pd.read_excel(z.open('raw/madagascar__Table A4.2 - v02 TuneuCorral et al. 2024.xlsx'),header=None);assert a.shape==(19,33);orders=a.iloc[2,1::2].tolist();assert len(set(orders))==16 and all(a.iloc[3,1::2]=='dry') and all(a.iloc[3,2::2]=='wet')
sp=[];totals=[]
for s in a.iloc[4:,0]:
 m=re.fullmatch(r'([A-Z][a-z]+ [a-z]+) \((\d+)\)',s);assert m,s;sp.append(norm(m[1]));totals.append(int(m[2]))
X=a.iloc[4:,1::2].to_numpy(float)/100;Y=a.iloc[4:,2::2].to_numpy(float)/100;assert np.isfinite(X).all() and np.isfinite(Y).all() and (X>=0).all() and (Y>=0).all();check(X.sum(1),np.ones(15));check(Y.sum(1),np.ones(15));check([sum(totals)],[454]);X/=X.sum(1)[:,None];Y/=Y.sum(1)[:,None]
meta=pd.DataFrame({'species':sp,'total_samples':totals,'atlas':np.isin(sp,list(atlas)),'atlas_acoustic':np.isin(sp,list(atlasac))})
# Companion A4.1 count table: archive, original file hash, cell parsing and row/column closure.
counts_zip=DATA/'fd13-season-counts.zip'
count_status='SEASON_DENOMINATOR_STOP';sel=[];count_sha=None
if counts_zip.exists():
 cz,count_sha=openzip('fd13-season-counts.zip','c298c50cf0512797e848ca7ecefecff1407a57bf0eb3b040cd4c47efb4c1de40')
 cr=json.loads(cz.read('receipt.json'));bb=cz.read(cr['file']);assert hashlib.md5(bb).hexdigest()==cr['md5']=='eff5d9a363094da6ca54e0fa03a8644c';assert hashlib.sha256(bb).hexdigest()==cr['sha256']=='ef2011b6acaf48e32d9dc15ac41e012ff9ab219227900b6e11a89f9b933bce46'
 c=pd.read_excel(io.BytesIO(bb),header=None);assert c.shape==(22,13);assert str(c.iloc[21,0]).strip()=='Grand Total'
 def parse(v):
  if pd.isna(v):raise ValueError('missing count')
  parts=str(v).strip().split('\n');total=0
  for x in parts:
   x=x.strip()
   if x=='-':continue
   assert re.fullmatch(r'\d+(?:\.0)?',x),repr(x)
   total+=int(float(x))
  return total
 names=[norm(str(v).split('\n')[0]) for v in c.iloc[6:21,0]];assert names==sp
 arr=np.array([[parse(v) for v in row] for row in c.iloc[6:21,1:12].itertuples(index=False,name=None)])
 published=np.array([parse(v) for v in c.iloc[21,1:12]])
 check(arr.sum(0),published);check(arr.sum(1),totals);check([arr.sum()],[454]);check([parse(v) for v in c.iloc[6:21,12]],totals)
 dry=[0,1,4,5,8,9];wet=[2,3,6,7,10];assert sorted(dry+wet)==list(range(11));assert all(c.iloc[4,j+1]=='dry' or pd.isna(c.iloc[4,j+1]) for j in dry);assert all(c.iloc[4,j+1]=='wet' or pd.isna(c.iloc[4,j+1]) for j in wet)
 meta['dry_samples']=arr[:,dry].sum(1);meta['wet_samples']=arr[:,wet].sum(1);check(meta.dry_samples+meta.wet_samples,totals);check([meta.dry_samples.sum(),meta.wet_samples.sum()],[221,233]);count_status='SEASON_DENOMINATORS_VERIFIED'
 meta[['species','dry_samples','wet_samples']].to_csv(ROOT/'verified_madagascar_season_counts.csv',index=False)
 for t in [5,10]:sel.append((f'min{t}',np.flatnonzero((meta.dry_samples>=t)&(meta.wet_samples>=t))))
sel.append(('all_profiles_descriptive',np.arange(len(sp))))

def hdist(a,b):return float(np.sqrt(.5*np.sum((np.sqrt(a)-np.sqrt(b))**2)))
M=[];MP=[]
for label,idx in sel:
 if len(idx)<3:M.append({'label':label,'taxa':len(idx),'status':'SUPPORT_STOP'});continue
 xx,yy=X[idx],Y[idx];n=len(idx);D=cdist(np.sqrt(xx)/np.sqrt(2),np.sqrt(yy)/np.sqrt(2));T=cdist(xx,yy,'cityblock')/2;off=~np.eye(n,dtype=bool);obs=float(np.trace(D)/n);check(np.diag(D),[hdist(x,y) for x,y in zip(xx,yy)]);
 if n<=8:perms=itertools.permutations(range(n));N=np.math.factorial(n) if hasattr(np,'math') else __import__('math').factorial(n);vals=np.array([np.mean(D[np.arange(n),p]) for p in perms]);rank=float((vals<=obs+1e-12).mean());mode='exact'
 else:
  rng=np.random.default_rng(20261204);N=9999;vals=np.array([np.mean(D[np.arange(n),rng.permutation(n)]) for _ in range(N)]);rank=float((1+(vals<=obs+1e-12).sum())/(N+1));mode='MC_9999_plus_observed'
 # Own dry predicts wet and vice versa, other species only vs all training means.
 rec={'label':label,'taxa':n,'within_H':obs,'between_H':float(D[off].mean()),'within_TV':float(np.trace(T)/n),'between_TV':float(T[off].mean()),'identity_lower_rank':rank,'permutations':N,'permutation_mode':mode}
 for direction,U,V in [('dry_to_wet',xx,yy),('wet_to_dry',yy,xx)]:
  for i,j in enumerate(idx):
   own=hdist(U[i],V[i])**2;other=hdist(np.delete(U,i,axis=0).mean(0),V[i])**2;mean=hdist(U.mean(0),V[i])**2;MP.append({'label':label,'direction':direction,'species':sp[j],'own_H2':own,'other_H2':other,'mean_H2':mean})
  d=[r for r in MP if r['label']==label and r['direction']==direction];rec[direction]={k:float(np.mean([r[k] for r in d])) for k in ('own_H2','other_H2','mean_H2')}
 M.append(rec)
meta.to_csv(OUT/'madagascar_support.csv',index=False);pd.DataFrame(MP).to_csv(OUT/'madagascar_predictions.csv',index=False)
pd.DataFrame([{'species':s,'season':season,'order':o,'wpoo_fraction':v} for season,A in [('dry',X),('wet',Y)] for s,row in zip(sp,A) for o,v in zip(orders,row)]).to_csv(OUT/'madagascar_profiles.csv',index=False)
# Lance: exact confirmed host assignment and original curated likely prey only.
L=[];LP=[];LM=[];available=set();
for site,hostfield in [('FtDrumNY','speciesID'),('FtHuachucaAZ','batspecies')]:
 h=pd.read_csv(z.open(f'raw/lance__{site}_16SrRNA_bat_identification_sequences_by_sample.csv'));assert h['sample'].notna().all();nlabels=h.groupby('sample')[hostfield].nunique();unique=h[h['sample'].isin(nlabels[nlabels==1].index)].drop_duplicates('sample').set_index('sample')[hostfield];unique=unique[unique.map(binomial)];V={};
 for locus in ['16S','18S']:
  d=pd.read_csv(z.open(f'raw/lance__{site}_{locus}rRNA_prey_sequences_by_sample_and_prey_taxon.csv'));d['host']=d['sample'].map(unique);eligible=d.host.notna()&d.host.eq(d.batsp)&d.phylum.eq('Arthropoda')&d.order.notna()&d.order.ne('');x=d[eligible].copy();x['species_norm']=x.host.map(norm);x=x.drop_duplicates(['sample','order']);v=x.groupby(['sample','order']).size().unstack(fill_value=0);assert (v.sum(1)>0).all();v=v.div(v.sum(1),axis=0);check(v.sum(1),np.ones(len(v)));V[locus]=v
  assert set(v.index)<=set(unique.index)
  for threshold in [5,10]:
   for s,ids in unique.groupby(unique).groups.items():
    k=sorted(set(ids)&set(v.index));p=v.loc[k].mean(0) if k else None;name=norm(s);L.append({'site':site,'locus':locus,'threshold':threshold,'species':name,'host_samples':len(ids),'positive_known_order_samples':len(k),'eligible':len(k)>=threshold,'atlas':name in atlas,'atlas_acoustic':name in atlasac,'excluded_prey_rows':int((~eligible).sum())})
    if len(k)>=threshold:
     if threshold==5:available.add(name)
     check([p.sum()],[1]);LP.extend({'site':site,'locus':locus,'support':'all_positive','threshold':threshold,'species':name,'order':o,'fraction':float(a),'samples':len(k)} for o,a in p.items())
  if site=='FtDrumNY' and locus=='16S':
   nn=d[eligible & d.notes.isna()];pv=nn.groupby(['sample','order']).size().unstack(fill_value=0).gt(0).astype(float);pv=pv.div(pv.sum(1),axis=0);k=sorted(set(pv.index)&set(v.index)&set(unique[unique.eq('Myotis lucifugus')].index));order=sorted(set(pv.columns)|set(v.columns));A=pv.reindex(index=k,columns=order,fill_value=0).mean(0);B=v.reindex(index=k,columns=order,fill_value=0).mean(0);LM.append({'site':site,'species':'myotis_lucifugus','comparison':'16S_exclude_nonlocal_notes','samples':len(k),'TV':float(np.abs(A-B).sum()/2),'H':hdist(A.to_numpy(),B.to_numpy())})
 common=set(V['16S'].index)&set(V['18S'].index)
 for s,ids in unique.groupby(unique).groups.items():
  for mode in ['paired_positive','all_positive']:
   i1=sorted(set(ids)&(common if mode=='paired_positive' else set(V['16S'].index)));i2=sorted(set(ids)&(common if mode=='paired_positive' else set(V['18S'].index)))
   if min(len(i1),len(i2))<5:continue
   order=sorted(set(V['16S'].columns)|set(V['18S'].columns));A=V['16S'].reindex(index=i1,columns=order,fill_value=0).mean(0);B=V['18S'].reindex(index=i2,columns=order,fill_value=0).mean(0);LM.append({'site':site,'species':norm(s),'comparison':mode,'samples_16S':len(i1),'samples_18S':len(i2),'TV':float(np.abs(A-B).sum()/2),'H':hdist(A.to_numpy(),B.to_numpy())})
  
LS=pd.DataFrame(L);LS.to_csv(OUT/'lance_support.csv',index=False);pd.DataFrame(LP).to_csv(OUT/'lance_profiles.csv',index=False);pd.DataFrame(LM).to_csv(OUT/'lance_marker_distances.csv',index=False)
# BatPest only a documented interaction support census; order integrity not certified.
p=pd.read_csv(z.open('raw/batpest__TuneuCorral etal 2023_BatPest_1.0.1.csv'),skiprows=1,encoding='latin1');assert not p.isna().any().any();assert p.shape==(2308,9)
p['bat']=p['Bat genus']+' '+p['Bat species'];p['name']=p.bat.map(norm);exact=p[p.bat.map(binomial)];unique=exact.drop_duplicates(['name','Pest genus','Pest species']);B=unique.groupby('name').size().rename('documented_pest_labels').to_frame();B['atlas']=B.index.isin(atlas);B['atlas_acoustic']=B.index.isin(atlasac);refs=exact.groupby('name').Reference.nunique();B['reference_strings']=refs;B.to_csv(OUT/'batpest_support.csv');bad=p.groupby('Pest genus')['Pest Order'].nunique();conflicts=p[p['Pest genus'].isin(bad[bad>1].index)][['Pest genus','Pest species','Pest Order','Reference']].drop_duplicates();conflicts.to_csv(OUT/'batpest_order_conflicts.csv',index=False)
receipt={'status':'NEW_DIET_SOURCES_CONTEXT_AND_SUPPORT_ONLY','protocol':'615f4a73238ea52bc12a3dd2c1177f5e895b1c43','intake_sha256':zh,'source_checks':len(rr['records']),'madagascar':{'support':count_status,'counts_archive_sha256':count_sha,'species':len(sp),'total_samples':sum(totals),'orders':len(orders),'atlas':int(meta.atlas.sum()),'atlas_acoustic':int(meta.atlas_acoustic.sum()),'results':M},'lance':{'eligible_species':sorted(available),'atlas_species':sorted(available&atlas),'atlas_acoustic_species':sorted(available&atlasac),'marker_distances':LM},'batpest':{'raw_rows':len(p),'exact_binomial_species':len(B),'unique_pest_links':len(unique),'references':p.Reference.nunique(),'atlas_species':int(B.atlas.sum()),'atlas_acoustic_species':int(B.atlas_acoustic.sum()),'conflicting_pest_genera':bad[bad>1].index.tolist(),'known_possible_mislabel':'Chinavia hilaris labelled Lepidoptera; do not use order traits until harmonization'},'checks':checks,'max_error':maxerr,'limits':['No seasonal causal inference; location and season confounded.','Only reported likely prey; positive sample support and locus biases.','Pest source restricted to documented agricultural pest taxa, no inferred diet fractions.','No new validated height observations or global model.']}
(OUT/'new_sources_receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print(json.dumps(receipt,indent=2,allow_nan=False))
