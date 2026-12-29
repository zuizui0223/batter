from pathlib import Path
import pandas as pd,numpy as np,re,json,hashlib,itertools,sys
P=Path(__file__).resolve().parent; R=P.parents[1]; D=Path(sys.argv[1]) if len(sys.argv)>1 else P.parents[2]/'artifacts/forest31_stage_v5/raw'; I=P/'inputs'; I.mkdir(exist_ok=True)
def save(d,n):d.to_csv(I/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def key(x):
 if pd.isna(x):return None
 x=str(x).lower().strip()
 return x if re.fullmatch(r'[a-z]+ [a-z]+(?:-[a-z]+)?',x) and x.split()[1] not in ('sp','spp','cf','aff','unknown','indet','unidentified') else None
m=[]
for x in json.loads((D/'mendfiles').read_text()):
 p=D/x['filename']; h=hashlib.sha256(p.read_bytes()).hexdigest();assert h==x['content_details']['sha256_hash'];m.append([p.name,x['content_details']['download_url'],h,len(p.read_bytes()),'CC BY 4.0','Wu 2026 10.17632/cygrwppdj7.1'])
for k,repo,pth,license in [('canfly','S-Majoros/Diptera_Dataset_Phylogenetic_Tree','DipteraTraitDataset_2024_Formatted.csv','CC0'),('lep','RiesLabGU/LepTraits','consensus/consensus.csv','see source publication and repository')]:
 s=json.loads((D/(k+'_tree.json')).read_text());p=D/(k+'.csv');b=p.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==next(x['sha'] for x in s['tree'] if x['path']==pth);m.append([p.name,f'https://raw.githubusercontent.com/{repo}/{s["sha"]}/{pth}',hashlib.sha256(b).hexdigest(),len(b),license,repo])
for k in ['madagascar','rice']:
 for x in json.loads((D/(k+'_files.json')).read_text()):
  p=D/(k+'_'+x['filename']);h=hashlib.sha256(p.read_bytes()).hexdigest();assert h==x['content_details']['sha256_hash'];m.append([p.name,x['content_details']['download_url'],h,len(p.read_bytes()),'see repository',k])
save(pd.DataFrame(m,columns=['file','url','sha256','bytes','license','source']),'source_receipts.csv')
# Named sample units remain anonymous. Retain order/family and exact binomial, original source identification.
def rows(d,cols,period,kind,groupfn):
 out=[]; aud=[]
 for j in cols:
  sample=str(d.iloc[1 if kind=='diet' else 0,j]); group=groupfn(sample)
  x=d.iloc[2 if kind=='diet' else 1:,:].copy()
  r=pd.to_numeric(x.iloc[:,j],errors='coerce').fillna(0); assert r.ge(0).all()
  isins=x.iloc[:,1].eq('Insecta'); z=x[isins&r.gt(0)]
  aud.append([kind,period,group,sample,len(z),int(r[isins].sum())])
  for i,v in z.iterrows():
   tr=v.iloc[-1] if kind=='env' else None
   order2=re.search(r'(?:^|;)o__([^;]+)',str(tr)); family2=re.search(r'(?:^|;)f__([^;]+)',str(tr)); species2=re.search(r'(?:^|;)s__([^;]+)',str(tr))
   out.append([kind,period,group,sample,i+1,v.iloc[2],v.iloc[3],key(v.iloc[5]) if v.iloc[7]=='Species' else None,v.iloc[7],int(r.loc[i]),order2.group(1) if order2 else None,family2.group(1) if family2 else None,key(species2.group(1).replace('_',' ')) if species2 else None])
 return out,aud
d=pd.read_excel(D/'Bat_Diet_Data.xlsx',sheet_name=0,header=None);d3=pd.read_excel(D/'Bat_Diet_Data.xlsx',sheet_name=1,header=None);e=pd.read_excel(D/'Environmental_Insect.xlsx',header=None)
L=[];A=[]
for x,c,p in [(d,range(9,64),1),(d,range(64,122),2),(d3,range(9,62),3),(e,range(9,45),0)]:
 l,a=rows(x,c,p,'diet' if p else 'env',lambda s:s[0]);L+=l;A+=a
l=pd.DataFrame(L,columns=['kind','period','group','sample','source_row','order','family','prey','rank','reads','alternate_order','alternate_family','alternate_prey']);save(l,'jinan_incidence.csv.gz');save(pd.DataFrame(A,columns=['kind','period','group','sample','positive_insect_rows','insect_reads']),'jinan_samples.csv')
# Compact independent traits. Full sources retained locally, matched records only in analysis outputs.
c=pd.read_csv(D/'canfly.csv');c=c[c.taxonRank.eq('species')].copy();c['prey']=c.scientificName.map(key); c=c[['prey','family','habitat','traitAssignmentLevelHabitat']].drop_duplicates();assert c.prey.is_unique; c['order']='Diptera';save(c,'canfly_species.csv')
b=pd.read_csv(D/'lep.csv');b['prey']=b.Species.map(key);b=b[b.prey.notna()].copy();b['order']='Lepidoptera';b['wing_cm_mid']=(b.WS_L+b.WS_U)/2;b['wing_cm_mid']=b.wing_cm_mid.where((b.WS_L>0)&(b.WS_U>=b.WS_L));b=b[['prey','order','Family','CanopyAffinity','wing_cm_mid']].rename(columns={'Family':'family'}); # require unique, exact
b=b[~b.prey.duplicated(keep=False)]; save(b,'leptraits_species.csv.gz')
# Additional source audits only (no guessed host identities).
a=pd.read_excel(D/'madagascar_MetaBarcoding_Madagascar_raw.xlsx');h=a[a.order_name.eq('Chiroptera')];m=a.class_name.eq('Insecta');out=[]
for s in a.columns[14:-3]:
 v=h[s].fillna(0); best=h.loc[v.idxmax()];out.append([s,int(v.sum()),best['scientific_name'],best['species_name'],int(v.max()),int(a.loc[m,s].sum()),int((a.loc[m,s]>0).sum())])
save(pd.DataFrame(out,columns=['sample','host_reads','dominant_motu_hit','source_species_annotation','dominant_reads','insect_reads','insect_positive_rows']),'madagascar_host_audit.csv')
a=pd.read_csv(D/'rice_data.csv');q=a.groupby(['site','year']).agg(n_dates=('date','nunique'),n_rows=('date','size'),n_distinct_prey=('Insa_log','nunique'),n_distinct_lep=('lepa_log','nunique')).reset_index();save(q,'rice_unit_audit.csv')
# frozen existing, named diet links, exclude possible same-source overlap; use distinct study-country units.
f=pd.read_csv(R/'database/tables/food_links.csv.gz',low_memory=False);f=f[f.food_kind.eq('pest insect, DNA extraction from faeces')&f.accepted_key.notna()&f.study.notna()&f.country.notna()].copy()
f=f[~f.study.str.contains('Andriollo|Bourlat|O.Rourke|Morales|Bullington|Seidensticker|Zhu et al|Kemp',case=False,regex=True,na=False)]
f['order']=f.food.str.extract(r'\(([^()]+)\)$')[0];f['prey']=f.food.str.replace(r'\s*\([^()]+\)$','',regex=True).map(key);f['bat']=f.accepted_key;f['unit']='BatPest|'+f.study+'|'+f.country
G=R/'analysis/prey_functional_niche_v1';a=pd.read_csv(G/'input_pr165_diets.csv.gz');a['bat']=a.accepted_key;a['prey']=a.prey.map(key);a['unit']=a.study
b=pd.read_csv(G/'input_pr168_montana.csv.gz');b=b[b.primary.eq(True)].copy();b['prey']=b.prey_species.map(key);b['unit']='Morales2026|'+b.cluster
c=pd.read_csv(G/'input_pr168_china.csv.gz');c=c[c.foo.gt(0)].copy();c['prey']=c.taxon.map(key);c['unit']='Zhu2024'
cols=['unit','bat','prey','order'];k=pd.concat([v[cols] for v in [f,a,b,c]]).dropna().drop_duplicates();save(k,'named_diet_links.csv.gz')
print('input rows',len(l),len(A),len(k))

# Keep only source trait records matching admitted diet/environment taxonomic names.
b=pd.read_csv(I/'leptraits_species.csv.gz');b=b[b.prey.isin(set(k.prey.dropna())|set(l.prey.dropna()))];save(b,'leptraits_species.csv.gz')
t=pd.read_csv(R/'database/tables/traits.csv.gz');save(t,'bat_traits.csv.gz')
f=pd.read_csv(R/'analysis/forest31_stage_v3/outputs/forest31_registered_support.csv');z=pd.read_csv(R/'database/tables/layer_records.csv.gz');z=z[z.landscape_id.isin(f.forest)];save(z[['tier','primary_representation','n_layers','effort','count','landscape_id','layer','accepted_key','method']],'forest_rows.csv.gz')
save(pd.read_csv(R/'analysis/forest31_stage_v3/inputs/local_cases.csv'),'apennines_bats.csv')
