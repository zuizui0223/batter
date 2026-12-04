"""FD12 source-specific fine prey-order profiles, no pooling across methods/studies.
Run after run_macro.py with same input dir. No new ecological fit.
"""
import io,sys,json,hashlib,zipfile,pathlib
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
ROOT=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path('/mnt/data');OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
PINS={'bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','fd12-source-intake.zip':'30f7523c5ecc41ac00ef92155a696c88c3e120608133b5a282d5887a06cc50c5','fd12-elton-pinned.zip':'808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd','crane-physical-lsa-crosswalk.zip':'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09'}
sha=lambda b:hashlib.sha256(b).hexdigest()
def az(n):
 p=DATA/n;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==PINS[n],n
 a=zipfile.ZipFile(p);assert a.testzip() is None;return a
norm=lambda s:s.str.strip().str.lower().str.replace(r'\s+','_',regex=True)
checks=0;maxerr=0.
def close(a,b,tol=1e-10):
 global checks,maxerr
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape;assert np.array_equal(np.isnan(a),np.isnan(b));v=np.isfinite(a)&np.isfinite(b);e=float(np.max(np.abs(a[v]-b[v]))) if v.any() else 0.;assert e<=tol,e;checks+=a.size;maxerr=max(maxerr,e)
def rho(x,y):
 x,y=np.asarray(x),np.asarray(y);v=np.isfinite(x)&np.isfinite(y);return float(spearmanr(x[v],y[v]).statistic) if v.sum()>=3 and np.ptp(x[v])>0 and np.ptp(y[v])>0 else None
z2=az('bat_vertical_fd_FD2.zip');zA=az('global-acoustic-traits-329.zip');zS=az('fd12-source-intake.zip');zE=az('fd12-elton-pinned.zip');zF=az('crane-physical-lsa-crosswalk.zip')
for x in json.loads(zS.read('receipt.json'))['records']:
 b=zS.read('raw/'+x['file']);assert len(b)==x['bytes'] and sha(b)==x['sha256'] and hashlib.md5(b).hexdigest()==x['md5']
b=z2.read('results/relative_profiles_and_fd.npz');assert sha(b)=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf';a=np.load(io.BytesIO(b),allow_pickle=False);names=a['species'];q=a['q'][list(a['scenario_names']).index('P3_reference')];assert len(names)==245
# Three macro domains reproduced using same scaling as FD2/FD10/FD12.
tr=pd.read_csv(zF.open('primary_LSA_physical.csv'));tr['species']=norm(tr['scientificName.iucn']);fx=np.log(tr.set_index('species')[['AR','WL_N_m2','mass_g_physical']]);F=(fx-fx.mean())/fx.std(ddof=0)
ac=pd.read_csv(zA.open('candidate_table.csv'));ac['species']=norm(ac.Species);ax=np.log(ac.set_index('species')[['PF','Band','Call  Dur']]);A=(ax-ax.mean())/ax.std(ddof=0)
el=pd.read_csv(zE.open('MamFuncDat.txt'),sep='\t',encoding='latin1');el=el[el.Scientific.notna()].copy();el['species']=norm(el.Scientific);el=el.set_index('species');dcols=['Diet-'+s for s in ['Inv','Vend','Vect','Vfish','Vunk','Scav','Fruit','Nect','Seed','PlantO']];ep=el[dcols]/100
profiles=[];fine_support=[];fine={};fine_dist=[]
def add_profiles(source,method,weight,mat,met):
 tot=mat.sum(0);keep=tot[tot>0].index;mat=mat[keep].div(tot[keep],axis=1);close(mat.sum(0).to_numpy(),np.ones(len(keep)));mt=met.loc[keep];res={}
 for name,grp in mt.groupby('species'):
  if len(grp)<5:continue
  if weight=='sample':v=mat[grp.index].mean(1)
  else:v=pd.concat([mat[sub.index].mean(1) for _,sub in grp.groupby('cluster')],axis=1).mean(1)
  close([v.sum()],[1.]);res[name]=v
  profiles.extend({'source':source,'method':method,'weight':weight,'species':name,'order':o,'fraction':float(x),'samples':len(grp),'clusters':grp.cluster.nunique()} for o,x in v.items())
 return pd.DataFrame(res).T.fillna(0)
def profile_metrics(A,B):
 sp=sorted(set(A.index)&set(B.index));order=sorted(set(A.columns)|set(B.columns));aa=A.reindex(index=sp,columns=order,fill_value=0);bb=B.reindex(index=sp,columns=order,fill_value=0);tv=np.abs(aa-bb).sum(1)/2;d1=cdist(np.sqrt(aa)/np.sqrt(2),np.sqrt(aa)/np.sqrt(2));d2=cdist(np.sqrt(bb)/np.sqrt(2),np.sqrt(bb)/np.sqrt(2));i=np.triu_indices(len(sp),1)
 return {'species':len(sp),'mean_TV':float(tv.mean()),'min_TV':float(tv.min()),'max_TV':float(tv.max()),'pair_distance_rho':rho(d1[i],d2[i]),'species_TV':tv.to_dict()}
def Rao(q,d):
 n=len(q);p=np.full(n,1/n);joint=p[:,None]*q;w=joint.sum(0);ph=joint/w;g=float(p@d@p);a=float(np.sum(w*np.einsum('ih,ij,jh->h',ph,d,ph)));b=max(0.,g-a);close([g],[float(sum(d[i,j]/n**2 for i in range(n) for j in range(n)))]);close([a],[float(sum(w[h]*sum(ph[i,h]*d[i,j]*ph[j,h] for i in range(n) for j in range(n)) for h in range(q.shape[1])))])
 return {'gamma':g,'beta':b,'fraction':b/g if g>1e-12 else None}
def source_projection(P,label):
 sp=sorted(set(P.index)&set(names)&set(A.index));
 if len(sp)<2:return {'species':len(sp),'status':'STOP'}
 j=np.array([list(names).index(s) for s in sp]);v=np.sqrt(P.loc[sp].to_numpy())/np.sqrt(2);d=cdist(v,v);out={'species':len(sp),'roster':sp,'fine_order':Rao(q[j],d),'status':'MODEL_ROSTER_DIAGNOSTIC_ONLY'}
 for i in range(len(sp)):
  for k in range(i+1,len(sp)):fine_dist.append({'source':label,'species1':sp[i],'species2':sp[k],'hellinger':d[i,k]})
 b=ep.reindex(sp).to_numpy();assert np.isfinite(b).all() and np.allclose(b.sum(1),1);v=np.sqrt(b)/np.sqrt(2);out['broad_food']=Rao(q[j],cdist(v,v))
 for key,v in [('F',F.loc[sp].to_numpy()),('A',A.loc[sp].to_numpy())]:out[key]=Rao(q[j],cdist(v,v))
 return out
za=zipfile.ZipFile(io.BytesIO(zS.read('raw/alberdi_publisher__41467_2020_14961_MOESM4_ESM.zip')));assert za.testzip() is None
metaA=pd.read_csv(za.open('sample.info.csv')).set_index('Sample');assert metaA.index.is_unique;metaA['species']=norm(metaA.Species);metaA['cluster']=metaA.Site;tables={p:pd.read_csv(za.open(p+'.taxonomy.TSS.tsv'),sep='\t',index_col=0) for p in ['epp','zeale']};shared=sorted(set(tables['epp'].columns[:-7])&set(tables['zeale'].columns[:-7]));assert len(shared)==263
pstore={}
for primer,d in tables.items():
 assert d.index.is_unique and d.Phylum.eq('Arthropoda').all();samples=d.columns[:-7];v=d[samples];assert v.notna().all().all() and v.ge(0).all().all() and set(samples)<=set(metaA.index);close(v.sum().to_numpy(),np.ones(len(samples)));valid_order=d.Order.notna()&d.Order.ne('');fine_support.append({'source':'Alberdi','primer':primer,'samples':len(samples),'shared_samples':len(shared),'otus':len(d),'orders':d.Order.nunique(),'unknown_order_otus':int((~valid_order).sum()),'unknown_relative_sequence_mass_mean':float(v.loc[~valid_order].sum().mean())})
 for cohort,keys in [('shared',shared),('all',list(samples))]:
  mat=v.loc[valid_order,keys];order=d.Order[valid_order];ot=(mat>0).groupby(order).sum();pr={'order_incidence':ot.gt(0).astype(float),'otu_incidence':ot.astype(float),'TSS_sequence':mat.groupby(order).sum()}
  for method,x in pr.items():
   for w in ['sample','cluster']:
    label=f'Alberdi_{primer}_{cohort}';P=add_profiles(label,method,w,x,metaA);pstore[(primer,cohort,method,w)]=P
for method in ['order_incidence','otu_incidence','TSS_sequence']:
 for w in ['sample','cluster']:
  fine['Alberdi_'+method+'_'+w]=profile_metrics(pstore['epp','shared',method,w],pstore['zeale','shared',method,w])
  if w=='sample':
   for p in ['epp','zeale']:fine['Alberdi_'+p+'_'+method+'_projection']=source_projection(pstore[p,'shared',method,w],p+'_'+method)
u=pd.read_csv(zS.open('raw/andriollo__Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv'),sep=';');assert len(u)==5224 and u.groupby('Sample_name')[['Dataset','Colony','Bat_species','Date','Season']].nunique().max().max()==1;u=u[u.Dataset.ne('Blank')&u.Diet.eq('Yes')].copy();u['species']='plecotus_'+u.Bat_species;assert u.Order.notna().all() and u.Size.gt(0).all();u['cluster']=u.Colony
pstore2={}
for source,d in u.groupby('Dataset'):
 met=d[['Sample_name','species','cluster']].drop_duplicates().set_index('Sample_name');assert met.index.is_unique;counts=d.drop_duplicates(['Sample_name','Order','ID_MOTU']).groupby(['Order','Sample_name']).size().unstack(fill_value=0);reads=d.groupby(['Order','Sample_name']).Size.sum().unstack(fill_value=0);fine_support.append({'source':'Andriollo_'+source,'samples':len(met),'species':met.species.nunique(),'colonies':met.cluster.nunique(),'sequence_rows':len(d),'orders':d.Order.nunique(),'reads':int(d.Size.sum())})
 for method,x in [('order_incidence',counts.gt(0).astype(float)),('MOTU_incidence',counts.astype(float)),('relative_reads',reads.astype(float))]:
  for w in ['sample','cluster']:
   P=add_profiles('Andriollo_'+source,method,w,x,met);pstore2[source,method,w]=P
   if w=='sample':fine['Andriollo_'+source+'_'+method+'_projection']=source_projection(P,source+'_'+method)
for method in ['order_incidence','MOTU_incidence','relative_reads']:
 fine['Andriollo_pooled_vs_replica_'+method]=profile_metrics(pstore2['PooledStool',method,'sample'],pstore2['Replica_Colonies_1_4_7',method,'sample'])
pd.DataFrame(profiles).to_csv(OUT/'order_profiles.csv',index=False);pd.DataFrame(fine_dist).to_csv(OUT/'fine_distance.csv',index=False)
receipt={'status':'COMPLETE_FINE_DIET_DIAGNOSTIC_ONLY','protocol':'7adda2c6f03f64cce3ee1d47c125d1ee8ba4b977','fine_support':fine_support,'fine':fine,'numeric_checks':checks,'max_error':maxerr,'limits':['Sample-level detections, not consumption amounts or independent animals.','Alberdi primers same individuals, not independent data; Andriollo sampling sets overlap colony contexts.','Only six and two exact atlas taxa; fixed-profile projection not observed height or calibrated resource preference.','Mexico linked repo code only, no processed data admitted.']}
(OUT/'fine_receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print(json.dumps(receipt,indent=2,allow_nan=False))
