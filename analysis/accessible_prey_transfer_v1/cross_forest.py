"""Two independent paired landscapes, transfer of fixed native taxonomic prey masks."""
from pathlib import Path
import numpy as np,pandas as pd,sys,zipfile,xml.etree.ElementTree as E,hashlib,json
P=Path(__file__).resolve().parent;A=P.parents[2]/'artifacts/accessible_prey_v1/raw'
sys.path.insert(0,str(P.parent/'functional_stage_niche_v1'))
from fit import fit,logloss
p=A/'swiss_mmc1_docx';ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with zipfile.ZipFile(p) as z:
 root=E.fromstring(z.read('word/document.xml'))
tab=root.findall('.//w:tbl',ns)[0];txt=lambda a:''.join(t.text or '' for t in a.findall('.//w:t',ns))
ro=[[txt(c) for c in rr.findall('w:tc',ns)] for rr in tab.findall('w:tr',ns)]
gr=None;masks={}
for row in ro[1:]:
 if row[0]:gr=row[0]
 if gr not in ['P. pipistrellus','LRE','MRE','SRE']:continue
 g='Ppipi' if gr=='P. pipistrellus' else gr
 masks.setdefault(g,[]).append(row[1])
assert masks=={'LRE':['Diptera','Lepidoptera','Coleoptera','Trichoptera'],'MRE':['Diptera','Lepidoptera','Hemiptera','Trichoptera'],'Ppipi':['Diptera','Lepidoptera','Hemiptera'],'SRE':['Diptera','Lepidoptera','Coleoptera','Arachnida']}
(P/'swiss_mask_receipt.json').write_text(json.dumps({'source_url':'https://ars.els-cdn.com/content/image/1-s2.0-S1439179126000927-mmc1.docx','sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'mask':masks},indent=2)+'\n')
groups=sorted(masks);z=pd.read_csv(P.parent/'paired_vertical_selection_v1/swiss_plot_year.csv')
z=z[z.y.notna()].copy();z['unit']=z['plot'].astype(str)+'_'+z.year.astype(str);z['landscape']='Switzerland'
cols=[g+'_contrast' for g in groups]
d=z[['landscape','unit','group','y']+cols].copy()
b=pd.read_csv(P.parent/'measured_resource_heights_v1/paired_bat_passes.csv')
def classify(key):
 if key=='pipistrellus_pipistrellus':return 'Ppipi'
 if key.startswith(('myotis_','plecotus_','barbastella_')):return 'SRE'
 if key.startswith(('pipistrellus_','hypsugo_')):return 'MRE'
 if key.startswith(('eptesicus_','nyctalus_','vespertilio_')):return 'LRE'
 return None
b['group']=b.key.map(classify);b=b[b.group.notna()];p0=b.groupby(['Plot','group'])[['canopy','ground']].sum();p0=p0[p0.sum(1)>0].reset_index()
r=pd.read_csv(P.parent/'measured_resource_heights_v1/plot_order_counts.csv').set_index(['Plot','Stratum'])
order=['Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera']
assert np.allclose(r[order].sum(1),r.Total_individuals)
new=[]
for v in p0.itertuples():
 a=r.loc[v.Plot]
 assert a.n_traps.nunique()==1
 row=dict(landscape='Apennines',unit=v.Plot,group=v.group,y=v.canopy/(v.canopy+v.ground))
 for g,ord0 in masks.items():
  inc=[x for x in ord0 if x in order]
  h=a[inc].sum(1)
  row[g+'_contrast']=np.log((h['canopy']+.5)/(h['ground']+.5))
 new.append(row)
I=pd.DataFrame(new);Q=pd.concat([d,I],ignore_index=True)
Q['generic']=Q[cols].mean(1);Q['own']=Q.apply(lambda x:x[x.group+'_contrast'],axis=1);Q['relative']=Q.own-Q.generic
for g in groups[1:]:Q['group_'+g]=Q.group.eq(g).astype(float)
core=['group_'+g for g in groups[1:]]
for g in groups:Q['interaction_'+g]=Q.own*Q.group.eq(g)
Q.to_csv(P/'cross_forest_cases.csv',index=False)
out=[]
for held,te in Q.groupby('landscape'):
 tr=Q[Q.landscape.ne(held)]
 assert tr.group.nunique()==te.group.nunique()==4
 mods={'guild':core,'generic':core+['generic'],'own':core+['own'],'own_relative':core+['generic','relative'],'guild_slope':core+['interaction_'+g for g in groups]}
 for g in groups:mods['same_'+g]=core+[g+'_contrast']
 for lam in [.1,.5,2.]:
  for nm,f in mods.items():
   pp=fit(tr,te,f,lam,weight='group')
   for rr,v in zip(te.itertuples(),pp):out.append([held,rr.unit,rr.group,lam,nm,rr.y,v,logloss(rr.y,v)])
V=pd.DataFrame(out,columns=['held_landscape','unit','group','ridge','model','y','p','loss']);V.to_csv(P/'cross_forest_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
S=V.groupby(['held_landscape','ridge','model','group']).agg(loss=('loss','mean'),rows=('unit','size')).reset_index()
S.to_csv(P/'cross_forest_group_scores.csv',index=False)
S.groupby(['held_landscape','ridge','model']).agg(loss=('loss','mean'),groups=('group','nunique'),rows=('rows','sum')).reset_index().to_csv(P/'cross_forest_scores.csv',index=False)
print('support',Q.groupby('landscape').agg(units=('unit','nunique'),rows=('y','size')).to_string())
print(pd.read_csv(P/'cross_forest_scores.csv').query('ridge==0.5').to_string(index=False))
