"""Additive integration. Use v2 SQLite for full native archive; --snapshot restores published int tables onto a v7 replay."""
import argparse,hashlib,json,sqlite3,shutil
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
a=argparse.ArgumentParser()
a.add_argument('base');a.add_argument('output');a.add_argument('--snapshot',action='store_true')
a=a.parse_args()
src,dst=Path(a.base),Path(a.output)
assert src.resolve()!=dst.resolve() and not dst.exists()
shutil.copyfile(src,dst)
c=sqlite3.connect(dst)
def blob(p):
    b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def read(p): return pd.read_csv(p,keep_default_na=False,na_values=[''],low_memory=False)
pins={'int_landscape.csv':'ef437390699dbe37cffdf333e9d6b4398d61ebf3','int_layer_obs.csv.gz':'370eb8c7aa504abb95c3f15ce116aa6c739e81c0','int_source.csv':'d26f38af39b333fc25c4f3a5ca6a9f10ea16358d','int_taxon.csv':'e1c0c598008c89c434f88a3c9ee929c223edd5ee','int_trait.csv.gz':'4d94f7e3e6fde032e21395c303775d2d3dad2989','int_trait_wide.csv':'12744c6a7e7de1de8279eceed6d5fe61cf41ab7b','int_species_attribute.csv':'b501991f096d920bd1c0acb321ed1fa30981a1e8'}
checks={}
for fn,sha in pins.items():
    p=P.parent/'v2/tables'/fn;assert blob(p)==sha
    name=fn.split('.')[0]; expected=read(p)
    if a.snapshot: expected.to_sql(name,c,index=False,if_exists='fail')
    got=pd.read_sql(f'SELECT * FROM {name}',c)
    # CSV export conflates empty text with NULL; verify all nonempty values and numeric values.
    pd.testing.assert_frame_equal(got.replace('',np.nan),expected.replace('',np.nan),check_dtype=False,check_exact=False,rtol=1e-12,atol=1e-12)
    checks[name]=len(got)
if a.snapshot:c.execute("create view int_default_frame as select * from int_layer_obs where tier in ('A','A+','B','C','I')")
o=pd.read_sql('select * from int_default_frame',c)
assert (o.landscape_id.nunique(),o.concept_key.nunique(),o.source_id.nunique())==(47,312,61)
assert o[o.tier=='A'].landscape_id.nunique()==31
assert not o.duplicated(['source_id','panel_id','station','period','layer_native','taxon_original']).any()
t=pd.read_sql('select * from int_taxon',c)
mp=t.dropna(subset=['concept_key']).groupby('taxon_key').concept_key.agg(lambda s:sorted(set(s)))
mp={k:v[0] for k,v in mp.items() if len(v)==1}
gpath=P/'guild_overlay.csv';assert blob(gpath)=='4c3cd4ea0df8c8fa30379b753654d28dbe00d37f'
g=read(gpath);g['concept_key']=g.sp.map(mp);g['mapping_status']=np.where(g.concept_key.notna(),'unique_registry_key','unmapped_or_ambiguous')
assert g.sp.is_unique
g.to_sql('int_guild_source',c,index=False,if_exists='fail')
rows=[]
for k in sorted(o.concept_key.dropna().unique()):
    z=g[g.concept_key==k];valid=z[(z.guild!='unknown') & (z.source_conflict==False)]
    direct=valid[valid.quality.isin(['species_mode','archive_mode','species_trophic'])]
    # Preserve contradictions rather than choose a favourable assignment.
    if z.source_conflict.any() or direct.guild.nunique()>1:
        guild,status='unknown','conflict'
    elif len(direct):
        guild=direct.guild.iloc[0];status='direct_mode' if direct.quality.isin(['species_mode','archive_mode']).any() else 'direct_trophic'
    elif valid.guild.nunique()==1:
        guild,status=valid.guild.iloc[0],'genus_consensus_only'
    else:guild,status='unknown','unresolved'
    rows.append(dict(concept_key=k,guild=guild,status=status,source_keys='|'.join(z.sp)))
gg=pd.DataFrame(rows);gg.to_sql('int_guild_concept',c,index=False,if_exists='fail')
hpath=P/'hodgkison2004_traits.csv';assert blob(hpath)=='d427f2b5c5cdbd5cdf90a05f267807ec4d0ac77d'
h=read(hpath);h['taxon_key']=h.taxon_original.str.lower().str.replace(' ','_',regex=False);h['concept_key']=h.taxon_key.map(mp)
h['aspect_ratio_ratio_of_means']=h.span_m**2/h.area_m2
h['wing_loading_N_m2_ratio_of_means']=9.80665*h.mass_kg/h.area_m2
h['source']='Hodgkison et al. 2004 Table 2; intake_v7'
h.to_sql('int_hodgkison_morphology',c,index=False,if_exists='fail')
# Separate sensitivity values, never overwrite original wide estimates.
w=pd.read_sql('select * from int_trait_wide',c).set_index('concept_key')
w=w.reindex(w.index.union(h.concept_key.dropna()))
ha=h.dropna(subset=['concept_key']).set_index('concept_key')
assert ha.index.is_unique
added={}
for col,field in [('aspect_ratio','aspect_ratio_ratio_of_means'),('wing_loading_N_m2','wing_loading_N_m2_ratio_of_means')]:
    v=ha[field].reindex(w.index);mask=w[col].isna() & v.notna()
    w[col+'_v3_proxy']=v;w[col+'_v3_filled']=w[col].fillna(v);added[col]=int((mask & w.index.isin(gg.concept_key)).sum())
w.reset_index().to_sql('int_trait_wide_v3',c,index=False,if_exists='fail')
r=read(P/'heldforest_main_prior.csv');assert (r.scenario=='main').all() and (r.forests<=9).all()
r['evidence_scope']='historical nine-forest primary scenario; not refit on v3'
r['source_code_blob']='605065c92c5f9961cc6490ee5a5f878a2d70329a'
r.to_sql('int_heldforest_prior_evidence',c,index=False,if_exists='fail')
c.execute("create view int_default_frame_v3 as select o.*,g.guild as guild_v3,g.status as guild_status_v3 from int_default_frame o left join int_guild_concept g using(concept_key)")
assert c.execute('select count(*) from int_default_frame_v3').fetchone()[0]==len(o)
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
c.commit()
summary={'base_mode':'snapshot_on_v7' if a.snapshot else 'full_v2','v2_tables_verified':checks,'default_landscapes':47,'default_species':312,'default_sources':61,'strict_paired_forests':31,'guild_raw_rows':len(g),'guild_mapped_rows':int(g.concept_key.notna().sum()),'guild_status_default':gg.status.value_counts().to_dict(),'guild_status_paired':gg[gg.concept_key.isin(o[o.tier=='A'].concept_key)].status.value_counts().to_dict(),'hodgkison_species_rows':len(h),'hodgkison_mapped':int(h.concept_key.notna().sum()),'new_proxy_coverage_default':added,'prior_evidence_rows':len(r),'integrity':'ok'}
print(json.dumps(summary,indent=2))
