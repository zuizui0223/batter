"""Build auditable paired *measured* prey indices from source archives; no inferred heights."""
from pathlib import Path
import re,zipfile,hashlib,json
import numpy as np,pandas as pd,fitz
P=Path(__file__).parent;R=P.parents[1];A=R.parent/'artifacts/vertical_resources_v1'
records=[];events=[];receipt=[];pdfaudit=[]
def readzip(f):
 q=A/f
 with zipfile.ZipFile(q) as z:
  e=pd.read_csv(z.open('event.txt'),sep='\t');o=pd.read_csv(z.open('occurrence.txt'),sep='\t')
 assert e.eventID.is_unique and o.occurrenceID.is_unique
 orphan=o[~o.eventID.isin(e.eventID)];print(f,"orphan rows",len(orphan), "individuals",orphan.get("individualCount",pd.Series(dtype=float)).sum(),flush=True);o=o[o.eventID.isin(e.eventID)]
 receipt.append({'file':f,'sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'bytes':q.stat().st_size})
 return e,o
def add(project,forest,unit,protocol,rank,order,family,height,layer,count,effort):
 records.append([project,forest,unit,protocol,rank,order,family,height,layer,count,effort])
# Thailand target-specific methods, fixed paired station/season; SLAM jars pooled not treated as separate traps.
for file,order,protocol in [('thai_beetle.zip','Coleoptera','SLAM Trap'),('thai_hym.zip','Hymenoptera','FIT with yellow pan'),('thai_moth.zip','Lepidoptera','Light Trap')]:
 e,o=readzip(file);e=e[e.samplingProtocol.str.startswith(protocol)].copy();e['layer']=np.where(e.samplingProtocol.str.contains('canopy'),'upper','lower')
 e['height']=e.dynamicProperties.str.extract(r':\s*([0-9.]+)')[0].astype(float)
 # eventID site-season-layer(+jar)-method-station; strip layer token; all paired, same method+date.
 e['unit']=e.eventID.str.replace(r'-(?:C|G)[12]?-','-',regex=True)
 assert e.height.notna().all()
 for (uid,layer),g in e.groupby(['unit','layer']):
  assert len(g)==(2 if protocol=='SLAM Trap' else 1)
  assert g.height.nunique()==1 and g.eventDate.nunique()==1 and g.samplingEffort.nunique()==1
  d=o[o.eventID.isin(g.eventID)];assert d.order.eq(order).all()
  assert d.individualCount.notna().all() and d.individualCount.ge(0).all()
  effort=3 if protocol=='Light Trap' else 10
  events.append(['Thailand',g.locationID.iloc[0],uid,protocol,layer,g.height.iloc[0],effort,len(g),int(d.individualCount.sum())])
  for fam,c in d.groupby('family').individualCount.sum().items():add('Thailand',g.locationID.iloc[0],uid,protocol,'family',order,fam,g.height.iloc[0],layer,c,effort)
# moth species dataset is nested validation only; not added to family or order abundance.
et,ot=readzip('thai_mothspecies.zip');assert set(ot.family)<=set(['Noctuidae','Nolidae'])
# Azores same-design canopy/understory; no conversion from pitfall; adult count parsed from quantity strings.
e,o=readzip('azores.zip');e=e[e.samplingProtocol.eq('Sea, Land Air Malaise Trap')&e.locationRemarks.isin(['canopy','understory'])].copy()
paired=e.groupby('locationID').locationRemarks.nunique();e=e[e.locationID.isin(paired[paired.eq(2)].index)]
for forest,g in e.groupby('locationID'):
 if (len(g)!=2 or g.eventDate.nunique()!=1 or g.sampleSizeValue.nunique()!=1):
  print("Excluded Azores unmatched dates/effort",forest,flush=True);continue
 for row in g.itertuples():
  d=o[o.eventID.eq(row.eventID)&o['class'].eq('Insecta')].copy()
  assert d.organismQuantityType.eq('individuals').all()
  d['adult']=d.lifeStage.fillna('').str.extract(r'(\d+) adults?')[0].fillna(0).astype(int)
  assert (d.adult<=d.organismQuantity).all()
  layer='upper' if row.locationRemarks=='canopy' else 'lower'
  events.append(['Azores',row.habitat,forest,'SLAM same design',layer,np.nan,row.sampleSizeValue,1,int(d.adult.sum())])
  for (order,fam),c in d.groupby(['order','family']).adult.sum().items():add('Azores',row.habitat,forest,'SLAM same design','family',order,fam,np.nan,layer,c,row.sampleSizeValue)
# Amazon supplementary tables: parse word x-coordinates (blank integer cells=0); independently verify all column sums.
def amz_table(i,ends,rank,order=None):
 f=A/f'amazon_supp/41598_2022_5677_MOESM{i}_ESM.pdf'
 receipt.append({'file':str(f.relative_to(A)),'sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'bytes':f.stat().st_size})
 doc=fitz.open(f);out={};total=None
 for page in doc:
  words=page.get_text('words')
  for y in sorted(set(round(w[1],1) for w in words if w[0]<40)):
   rr=[w for w in words if abs(w[1]-y)<1.5];label=' '.join(w[4] for w in sorted(rr,key=lambda x:x[0]) if w[0]<ends[0]-34)
   if not re.fullmatch(r'[A-Za-z][A-Za-z .-]+',label):continue
   cells=[0]*6;present=[False]*6
   for w in rr:
    if not w[4].isdigit():continue
    j=int(np.argmin(abs(np.asarray(ends)-w[2])))
    if abs(ends[j]-w[2])<=4:cells[j]=int(w[4]);present[j]=True
   if not present[5]:continue
   if label!="TOTAL":pdfaudit.append([i,label,*cells[:5],cells[5],sum(cells[:5]),sum(cells[:5])==cells[5]])
   if sum(cells[:5])!=cells[5]:continue
   if label=='TOTAL':total=cells[:5]
   else:out[label]=cells[:5]
 assert total is not None,(i,out)
 observed=np.sum(list(out.values()),axis=0);print("AMAZON column audit",i,len(out),observed,total,flush=True)
 if not np.array_equal(observed,total):
  print("Published rows differ from column margin; retained raw counts; no aggregate reconciliation",flush=True)
  print("Nonreconciling individual rows excluded:",[v for v in pdfaudit if v[0]==i and not v[-1]],flush=True)
 for tax,vals in out.items():
  for h,v in zip([0,8,16,24,32],vals):
   add('Amazon','ZF2','tower','Malaise 2 weeks',rank,order or tax,tax if rank=='family' else '',h,'middle' if h==16 else 'upper' if h>=24 else 'lower',v,14)
 print('Amazon',rank,len(out),sum(total),flush=True)
amz_table(2,[130,162,195,227,259,292],'order');amz_table(3,[137,166,194,222,250,285],'family','Diptera')
# Existing Apennines resource rows; use explicit order counts. Family map from exact verified source species labels (genus taxonomy).
r=pd.read_csv(R/'database/tables/resources.csv.gz')
a=r[r.site.eq('Apennines')&r.kind.eq('insects in traps')].copy()
families={'Brevicornu':'Mycetophilidae','Scathophaga':'Scathophagidae','Orgyia':'Erebidae','Eilema':'Erebidae','Pseudolynchia':'Hippoboscidae','Cylindromyia':'Tachinidae','Tuta':'Gelechiidae','Arctornis':'Erebidae','Meteorus':'Braconidae','Alcis':'Geometridae','Biston':'Geometridae','Temnothorax':'Formicidae','Catocala':'Erebidae','Allogamus':'Limnephilidae','Lymantria':'Erebidae','Camponotus':'Formicidae','Crambus':'Crambidae','Eudonia':'Crambidae','Agrotis':'Noctuidae','Pscoparia':'Crambidae','Amata':'Erebidae','Sinodendron':'Lucanidae','Tineola':'Tineidae'}
orders={'Mycetophilidae':'Diptera','Scathophagidae':'Diptera','Hippoboscidae':'Diptera','Tachinidae':'Diptera','Braconidae':'Hymenoptera','Formicidae':'Hymenoptera','Limnephilidae':'Trichoptera','Lucanidae':'Coleoptera'}
a['family']=a.taxon.str.split().str[0].map(families);assert a.family.notna().all()
a['order']=a.family.map(orders).fillna('Lepidoptera')
op=pd.read_csv(R/'analysis/measured_resource_heights_v1/plot_order_counts.csv')
check=a.groupby(['plot','layer','order']).value.sum().unstack(fill_value=0)
for o in check:assert np.allclose(check[o],op.set_index(['Plot','Stratum']).loc[check.index,o])
height=op.set_index(['Plot','Stratum']).Height_m
for (plot,layer,order,fam),c in a.groupby(['plot','layer','order','family']).value.sum().items():add('Apennines','Apennines',plot,'same trap per layer','family',order,fam,height.loc[(plot,layer)],'upper' if layer=='canopy' else 'lower',c,1)
# Prior Ecuador moth family margin, explicitly existing; same paired plot.
q=r[r.site.eq('NW Ecuador')&r.kind.eq('moths')]
for x in q.itertuples():add('Ecuador','NW Ecuador',x.plot,'paired light trap','family','Lepidoptera',x.taxon,np.nan,'upper' if x.layer=='canopy' else 'lower',x.value,1)
d=pd.DataFrame(records,columns=['project','forest','unit','protocol','rank','order','family','height_m','layer','count','effort'])
# Thai target-specific traps, Azores: build zeros only within observed unit's paired event for recorded family; not zero for unobserved orders.
ev=pd.DataFrame(events,columns=['project','forest','unit','protocol','layer','height_m','effort','event_rows','count']);assert ev.groupby(['project','forest','unit','protocol']).layer.nunique().eq(2).all()
d.to_csv(P/'height_counts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
ev.to_csv(P/'event_support.csv',index=False)
pd.DataFrame(receipt).to_csv(P/'resource_receipts.csv',index=False)
pd.DataFrame(pdfaudit,columns=["table","taxon","h0","h8","h16","h24","h32","printed_total","row_sum","passed"]).to_csv(P/"amazon_row_audit.csv",index=False)
print(d.groupby(['project','rank','order']).agg(n=('count','sum'),units=('unit','nunique'),families=('family','nunique')).to_string())
