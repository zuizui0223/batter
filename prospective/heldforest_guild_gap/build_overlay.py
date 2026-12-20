import pandas as pd, numpy as np, sqlite3, zipfile, io, hashlib,base64,sys
from pathlib import Path
def overlay(decisions,blob,voss,extra):
 assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
 db=sqlite3.connect(':memory:');db.deserialize(zipfile.ZipFile(io.BytesIO(blob)).read('BatVerticalDB_v0.9_design.sqlite'))
 n=pd.read_sql("select taxon_key as sp,value as native,source_blob from trait_source_values where source='functional' and source_field='guild'",db)
 native={'OA':'aerial','EA':'aerial','NG':'animal_glean','NF':'flutter','ET':'trawl'}
 n['group']=n.native.map(native);assert n.group.notna().all()
 v=voss.copy();v['source']='https://doi.org/10.1206/4019.1';v['locator']='Appendix species entry, extracted text line '+v.line.astype(str);v['kind']='mode'
 e=pd.concat([v[extra.columns],extra],ignore_index=True)
 labels={'aerial insectivore':'aerial','gleaning animalivore':'animal_glean','gleaning frugivore':'fruit','gleaning nectarivore':'nectar','gleaning omnivore':'omnivore','gleaning sanguivore':'blood','frugivore':'fruit','nectarivore':'nectar','sanguivore':'blood'}
 e['group']=e.label.map(labels);assert e.group.notna().all()
 e=e.drop_duplicates(['sp','group','source']).copy();assert e.groupby('sp').group.nunique().max()==1
 direct=e.drop_duplicates('sp').set_index('sp')
 nn=n.set_index('sp')
 # Voss priority for broad schemes, archive codes retain finer modes and disagreement flags.
 candidates=pd.concat([direct[['group']],nn.loc[~nn.index.isin(direct.index),['group']]])
 candidates['genus']=candidates.index.str.split('_').str[0]
 gen=candidates.groupby('genus').group.agg(lambda s:'|'.join(sorted(s.unique())))
 sizes=candidates.groupby('genus').size()
 rows=[]
 for sp in sorted(decisions.taxon_key.dropna().unique()):
  genus=sp.split('_')[0];raw=nativegroup=ngsrc=''
  if sp in nn.index:raw=nn.loc[sp,'native'];nativegroup=nn.loc[sp,'group'];ngsrc=nn.loc[sp,'source_blob']
  if sp in direct.index:
   v=direct.loc[sp];group=v.group;quality='species_'+v.kind;source=v.source;locator=v.locator;label=v.label
  elif nativegroup:
   group=nativegroup;quality='archive_mode';source='frozen trait_source_values:'+ngsrc;locator='guild';label=raw
  elif genus in gen.index and '|' not in gen[genus]:
   group=gen[genus];quality='genus_consensus';source='same-genus direct source pool';locator='n='+str(sizes[genus]);label=''
  else:group='unknown';quality='unknown';source='';locator='';label=''
  rows.append(dict(sp=sp,guild=group,quality=quality,source=source,locator=locator,source_label=label,native_code=raw,native_group=nativegroup,native_blob=ngsrc,source_conflict=bool(nativegroup and group!=nativegroup)))
 x=pd.DataFrame(rows)
 diet=decisions[['taxon_key','det_fruit','det_inv','det_nect','det_vend','det_vect','det_vfish','det_vunk','det_scav','det_seed','det_plantother']].drop_duplicates().dropna(subset=['taxon_key'])
 assert diet.taxon_key.is_unique
 z=diet.drop(columns='taxon_key');v=np.column_stack([z.det_fruit,z.det_nect,z.det_inv,z[['det_vend','det_vect','det_vfish','det_vunk','det_scav']].sum(axis=1,min_count=5)])
 names=np.array(['fruit','nectar','invertebrate','vertebrate'])
 ok=z.notna().all(axis=1)&np.isclose(z.sum(axis=1),100);wins=v>=50
 diet['diet_proxy']=np.where(ok,np.where(wins.sum(1)==1,names[wins.argmax(1)],'mixed'),'unknown')
 return x.merge(diet[['taxon_key','diet_proxy']].rename(columns={'taxon_key':'sp'}),on='sp',validate='1:1')
if __name__=='__main__':
 d=pd.read_csv(sys.argv[1]);blob=Path(sys.argv[2]).read_bytes()
 if sys.argv[2].endswith('.b64'):blob=base64.b64decode(blob)
 x=overlay(d,blob,pd.read_csv(sys.argv[3]),pd.read_csv(sys.argv[4]));x.to_csv(sys.argv[5],index=False);print(x.quality.value_counts().to_string());print('Unknown:', ' '.join(x.query("guild=='unknown'").sp))
