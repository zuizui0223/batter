"""Prepare actual published diet and trait tables; inputs pinned and verified."""
from pathlib import Path
import pandas as pd,numpy as np,hashlib,json,zipfile,io,re
import openpyxl
P=Path(__file__).resolve().parent; R=P.parents[1]; A=P.parents[2]/'artifacts/accessible_prey_v1/raw'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
mt=json.loads((A/'montana_tree').read_text())
receipt=[]
for e in mt['tree']:
 if e['type']!='blob':continue
 n=e['path'];p=A/('montana_'+n.replace('/','_'));b=p.read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==e['sha']
 receipt.append(dict(file=p.name,sha256=sha(p),bytes=len(b),url='https://raw.githubusercontent.com/smorales-mpgranch/MPG-Ranch-Bat-Diet-Study-2026/'+mt['sha']+'/'+n,git_blob=e['sha']))
for n,u in [('china_static_zip','https://mdpi-res.com/d_attachment/animals/animals-14-00815/article_deploy/animals-14-00815-s001.zip'),('china_xml','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10931436/fullTextXML'),('montana_xml','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13851398/fullTextXML')]:
 p=A/n;receipt.append(dict(file=n,sha256=sha(p),bytes=p.stat().st_size,url=u))
(P/'source_receipts.json').write_text(json.dumps(receipt,indent=2)+'\n')
m=pd.read_csv(A/'montana_metadata_bats.csv').set_index('Sample_ID');o=pd.read_csv(A/'montana_otu_table.csv').set_index('ASV');t=pd.read_csv(A/'montana_tax_table.csv').set_index('ASV')
s=pd.read_csv(A/'montana_sample_list.csv')
assert len(m)==234 and len(o.columns)==234 and set(m.index)==set(o.columns) and set(t.index)==set(o.index)
assert m.index.is_unique and m.Sample_ID_2.is_unique and m.Sample_ID_2.isin(s.Sample_ID).all()
m['cluster']=np.select([m.Longitude<-113.5,m.Longitude<-111.5],['Western','Central'],default='Eastern')
for k,(lon,lat) in {'Western':(-113.9810,46.71516),'Central':(-112.4467,46.43764),'Eastern':(-110.8537,46.84127)}.items():
 w=m.cluster==k;dy=np.deg2rad(m.loc[w,'Latitude']-lat);dx=np.deg2rad(m.loc[w,'Longitude']-lon)
 m.loc[w,'km']=6371.0072*2*np.arcsin(np.sqrt(np.sin(dy/2)**2+np.cos(np.deg2rad(lat))*np.cos(np.deg2rad(m.loc[w,'Latitude']))*np.sin(dx/2)**2))
m=m[(m.km<=5)&~m.Sample_ID_2.isin(['EPFU53','MYTH07'])].copy()
m['asv_reads']=o[m.index].sum();m=m[m.asv_reads>=100]
m['genus_reads']=o.loc[t.Genus.notna().reindex(o.index),m.index].sum();m['primary']=m.genus_reads>=100
assert len(m)==156 and sum(m.primary)==124
aliases={'EPFU':'eptesicus_fuscus','LACI':'lasiurus_cinereus','LANO':'lasionycteris_noctivagans','MYEV':'myotis_evotis','MYLU':'myotis_lucifugus','MYVO':'myotis_volans','MYTH':'myotis_thysanodes'}
m['bat']=m.Bat_Species.map(aliases);assert m.bat.notna().all();m['sample']=m.index
# export no raw individual coordinates, sample names replaced by deterministic anonymous codes.
m['sid']=['MT%03d'%i for i in range(len(m))]
M=m[['sid','bat','cluster','Year','Month','primary','genus_reads','asv_reads']].copy();M.to_csv(P/'montana_samples.csv',index=False)
rows=[]
for sample,r in m.iterrows():
 ids=o.index[o[sample]>0];q=t.loc[ids];q=q[q.Order.notna()]
 for a,z in q.iterrows():rows.append([r.sid,r.bat,r.cluster,r.primary,a,z.Order,z.Family,z.Genus,z.Species])
D=pd.DataFrame(rows,columns=['sample','bat','cluster','primary','asv','order','family','prey_genus','prey_species'])
D.to_csv(P/'montana_links.csv.gz',index=False,compression={'method':'gzip','mtime':0})
# Only accession IDs matching original curated taxonomy, individual worksheets (All is derived, no duplicate counting).
w=openpyxl.load_workbook(A/'montana_PreyMetrics_BySpecies.xlsx',read_only=True,data_only=True)
x=[]
for sh in w:
 if sh.title=='All':continue
 for row in list(sh.values)[1:]:
  if not isinstance(row[0],str) or row[0].strip() not in t.index:continue
  a=row[0].strip();v=row[9]
  if isinstance(v,(float,int)) and v>0:x.append([sh.title,a,v/1000])
X=pd.DataFrame(x,columns=['sheet','asv','length_mm'])
a=X.groupby('asv').length_mm.agg(['size','min','max','median']).reset_index();a['relative_span']=(a['max']-a['min'])/a['median']
a['valid']=a.relative_span.le(.2)
a.to_csv(P/'voucher_audit.csv',index=False)
# strict consistency gate; one consensus length per prey ASV, do not create independent voucher records.
V=a[a.valid].rename(columns={'median':'length_mm'}).merge(t[['Order','Family','Genus']].reset_index().rename(columns={'ASV':'asv','Order':'order','Family':'family','Genus':'prey_genus'}),on='asv',validate='one_to_one')
V[['asv','length_mm','size','order','family','prey_genus']].to_csv(P/'voucher_lengths.csv',index=False)
# China source table with taxon-level incidence frequencies, not samples.
with zipfile.ZipFile(A/'china_static_zip') as z:
 w=openpyxl.load_workbook(io.BytesIO(z.read('Supplementary Materials.xlsx')),read_only=True,data_only=True)
 cname={'H.armiger':'hipposideros_armiger','T.melanopogon':'taphozous_melanopogon','A.stoliczkanus':'aselliscus_stoliczkanus','M.fuliginosus':'miniopterus_fuliginosus'}
 Q=[]
 for sh in w:
  order=family=None
  for rr in list(sh.values)[1:]:
   if rr[0]:order=str(rr[0]).strip()
   if rr[1]:family=str(rr[1]).strip()
   if rr[2] and isinstance(rr[4],(float,int)) and rr[4]>0 and order:Q.append([cname[sh.title],order,family,str(rr[2]).strip(),rr[4],rr[3]])
C=pd.DataFrame(Q,columns=['bat','order','family','taxon','foo','rra'])
C.to_csv(P/'china_links.csv',index=False)
# canonical traits, no imputation. Consumed-order list training, broad trait cohort.
traits=pd.read_csv(R/'database/tables/traits.csv.gz').merge(pd.read_csv(R/'database/tables/species.csv.gz')[['accepted_key','genus','family']],on='accepted_key',validate='one_to_one').rename(columns={'accepted_key':'bat'})
fields=['mass_g','peak_frequency_khz','aspect_ratio','wing_loading_N_m2']
traits=traits[traits[fields].gt(0).all(axis=1)&traits.diet_invertebrate_pct.ge(50)].copy();traits[['bat','genus','family']+fields].to_csv(P/'bat_traits.csv',index=False)
f=pd.read_csv(R/'database/tables/food_links.csv.gz')
f=f[f.source.str.startswith('BatPest',na=False)&f.food_kind.str.contains('DNA',na=False)].copy()
# prevent overlapping study source (BatPest 2023 predates China 2024, Montana 2026 includes 2021 old data; exclude prior Bullington by name).
f=f[~f.study.str.contains('Bullington|Morales|Seidensticker|Zhu,? 2024|Zhu et al.? 2024',case=False,na=False)]
f['order']=f.food.str.extract(r'\(([A-Za-z]+)\)$')[0].replace({'Homoptera':'Hemiptera','Isoptera':'Blattodea','Psocoptera':'Psocodea'})
f=f[f.accepted_key.isin(traits.bat)&f.order.notna()&f.study.notna()&~f.order.eq('Trombidiformes')].copy()
f['unit']=f.study+'|'+f.country.fillna('unknown');f=f.drop_duplicates(['accepted_key','unit','food','order'])
f=f[f.accepted_key.isin(f.groupby('accepted_key').food.nunique().loc[lambda x:x>=3].index)]
f[['accepted_key','unit','food','order']].rename(columns={'accepted_key':'bat','food':'prey'}).to_csv(P/'training_links.csv.gz',index=False,compression={'method':'gzip','mtime':0})
# public trait lengths; exact same source used in prior PR; derived anonymized size quantile priors and taxon_id for matching moth catches.
path=P.parents[2]/'artifacts/interaction_v1/logghe_dwca.zip'
assert sha(path)=='ffc505f8f642925a3323ce28228178d36a1e9d4aab24b55298d674a1d9f8873d'
with zipfile.ZipFile(path) as z:
 t=pd.read_csv(z.open('taxon.txt'),sep='\t');v=pd.read_csv(z.open('measurementorfacts.txt'),sep='\t').query("measurementType=='Body_size'")
 assert v.measurementUnit.eq('mm').all() and v.id.is_unique
 L=t.merge(v[['id','measurementValue']],on='id',validate='one_to_one').rename(columns={'measurementValue':'length_mm'})
 L.length_mm=pd.to_numeric(L.length_mm);assert L.length_mm.gt(0).all()
L[['taxonID','order','family','length_mm']].to_csv(P/'logghe_lengths.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('Montana',len(M),int(M.primary.sum()),D.shape,'voucher',len(V),'inconsistent',int((~a.valid).sum()),'China',len(C),'complete',C[C.bat.isin(traits.bat)].bat.nunique(),'training',f.accepted_key.nunique(),len(f),'traits',len(traits))
print('Montana primary',M[M.primary].groupby('cluster').size().to_dict(),M[M.primary].groupby('bat').size().to_dict())
