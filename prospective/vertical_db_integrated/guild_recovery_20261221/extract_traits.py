"""Generate source-native targeted matches from pinned public source files."""
import sys,sqlite3,re,hashlib
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
base,afro,elton,mdd=sys.argv[1:5]
c=sqlite3.connect(base)
u=set(pd.read_sql("select concept_key from int_guild_concept where status in ('unresolved','conflict')",c).concept_key)
assert len(u)==134
def norm(x):return re.sub(r'\s+','_',str(x).lower().strip())
d=pd.read_csv(mdd,usecols=['MDD_species','MDD_species_id','MDD_original_combination','MDD_genus','MDD_specificEpithet','MDD_order'],low_memory=False)
d=d[d.MDD_order.eq('Chiroptera') & d.MDD_species_id.notna()]
mp={}
for _,r in d.iterrows():
 for k in [r.MDD_species,r.MDD_original_combination,str(r.MDD_genus)+' '+str(r.MDD_specificEpithet)]:
  mp.setdefault(norm(k),set()).add(int(r.MDD_species_id))
def mid(k):
 v=mp.get(k,set());return next(iter(v)) if len(v)==1 else None
a=pd.read_csv(Path(afro)/'AfroBaT_feeding_strategy.csv',encoding='latin1')
b=pd.read_csv(Path(afro)/'AfroBaT_trophic_guild.csv',encoding='latin1')
a=a.merge(b[['Code','Insectivorous','Frugivorous','Nectarivorous','Carnivorous']],on='Code',validate='1:1')
e=pd.read_csv(elton,sep='\t',encoding='latin1')
a['source_key']=a.SpeciesEpithet.map(norm);e['source_key']=e.Scientific.map(norm)
# Documented combinations, not fuzzy matches. MDD v2 split history means old
# Phyllostomus stenops should be treated in the historical broad sense.
aliases={'phyllostomus_stenops':('phylloderma_stenops','https://www.gbif.org/taxon/4H6DZ'),
         'vampyressa_macconnelli':('mesophylla_macconnelli','https://www.mammaldiversity.org/taxon/1005031/')}
# No fuzzy matching; unique exact or unique same MDD identifier, retaining original labels.
for src,name,fields in [(a,'afrobat',['Code','SpeciesEpithet','Flycatching','Gleaning','Hawking','Trawling','Hovering','Perching','Insectivorous','Frugivorous','Nectarivorous','Carnivorous']),(e,'elton',['Scientific','MSW3_ID']+[x for x in e if x.startswith('Diet-')])]:
 src['mdd_id']=src.source_key.map(mid)
 rows=[]
 for k in sorted(u):
  x=src[src.source_key.eq(k)]
  if len(x)==0 and mid(k) is not None:x=src[src.mdd_id.eq(mid(k))]
  manual=False
  if len(x)==0 and k in aliases:
   x=src[src.source_key.eq(aliases[k][0])];manual=True
  if len(x)!=1:continue
  r=x.iloc[0];rows.append(dict(concept_key=k,source_key=r.source_key,match='documented_combination' if manual else ('exact' if k==r.source_key else 'unique_MDD_v2.0'),match_reference=aliases[k][1] if manual else '',mdd_id=mid(r.source_key),**{f:r[f] for f in fields}))
 z=pd.DataFrame(rows);z.to_csv(P/f'{name}_matched.csv',index=False)
 print(name,len(z))
