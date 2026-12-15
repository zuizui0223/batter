import pandas as pd,numpy as np,zipfile,hashlib,sys
from pathlib import Path
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='bb39de1409b64d27a8b9e166727f3d5b8e50a227347848a69d2ec4437029158a'
z=zipfile.ZipFile(p)
def read(f):
 return pd.read_table(z.open(next(n for n in z.namelist() if n.endswith('/inputs/dsel5_results/'+f))),compression='gzip' if f.endswith('.gz') else None,keep_default_na=False).query("setting=='primary'").copy()
out=[]
def add(site,mode,sp,d):
 n=d.get('N',0);l=n+d.get('L',0);a=d.sum()
 out.append([site,mode,sp,n,l,a,n/a,l/a,n/l])
u=pd.read_table('UK.tsv')
assert len(u)==79
for sp in ['auritus','austriacus']:
 for k in [3,2,1]:
  add('England','pooled' if k==3 else 'confidence_le_'+str(k),sp,u[u.confidence<=k].groupby('group')[sp].sum())
d=read('category_dictionary.tsv').set_index('category')
for site,key,prefix,col in [('Germany','source','hartke','source_training_label_detections'),('Geneva','target','andriollo','target_label_detections')]:
 x=read(key+'_profiles.tsv.gz')
 if key=='source':
  support=read('source_context_support.tsv')
  x=x.merge(support[['colony','round','n_positive_EP']],on=['colony','round'],validate='many_to_one')
  x.preclosure_value*=x.n_positive_EP
 assert np.allclose(x.preclosure_value,x.preclosure_value.round())
 x['count']=x.preclosure_value.round().astype(int)
 assert (x.groupby('category')['count'].sum()==d[col].sort_index()).all()
 x['group']=np.where(x.category=='Noctuidae','N',np.where(x.category.map(d[prefix+'_original_hierarchies']).str.contains('Lepidoptera',regex=False),'L','O'))
 for sp,w in x.groupby('species'):
  add(site,'pooled',sp.split()[1],w.groupby('group')['count'].sum())
  v=w.groupby(['colony',w.columns[3],'group']).d.sum().unstack()
  add(site,'equal_colony',sp.split()[1],v.groupby(level=0).mean().mean())
r=pd.DataFrame(out,columns='site mode species N Lep all N_all Lep_all N_Lep'.split())
r.to_csv('results.tsv',sep='\t',index=False)
print(r.round(5).to_string(index=False))
parts=[]
for (site,mode),w in r.groupby(['site','mode']):
 w=w.set_index('species').loc[['auritus','austriacus']]
 a,b=w.Lep_all
 c,e=w.N_Lep
 l=(b-a)*(c+e)*50
 n=(e-c)*(a+b)*50
 total=(b*e-a*c)*100
 assert abs(total-l-n)<1e-10
 parts.append([site,mode,l,n,total])
pd.DataFrame(parts,columns=['site','mode','Lep_component_pp','within_Lep_component_pp','total_pp']).to_csv('components.tsv',sep='\t',index=False)
