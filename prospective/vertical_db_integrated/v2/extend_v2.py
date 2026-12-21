"""Integrated DB v2 = v1 + new landscapes + isotope channel + trait layer.

Usage: python extend_v2.py INTEGRATED_V1.sqlite EXT_DIR V2_SOURCES_DIR OUTPUT_V2.sqlite

Adds to int_layer_obs / int_source / int_taxon / int_landscape (v1 rows untouched):
  B:bonaccorso_bci   Barro Colorado Island, Panama (Bonaccorso 1979, Tables 6/14/16 + text), ground 0-3 m vs subcanopy 3-12 m
  I:rex_<forest>_<season>  Rex et al. 2011 isotope-derived plant-food source height (+ capture height) at La Selva and Tiputini
  M/pending rows for every source screened in this round (v2_sources/pending_sources_20261221.csv)
New tables:
  int_trait               one row per concept x trait x source (DB trait_source_values + repo trait tables)
  int_trait_wide          one row per concept: first available value per trait, source priority documented
  int_species_attribute   literature-coded foraging stratum (macro_foraging_wings), kept apart from observations
"""
import sqlite3, sys, re, json, shutil
from pathlib import Path
import pandas as pd, numpy as np

v1, ext, v2src, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
assert not out.exists(), 'refuse to overwrite'
shutil.copy(v1, out)
c = sqlite3.connect(out)
q = lambda s: pd.read_sql(s, c)
obs0 = q('select * from int_layer_obs'); src0 = q('select * from int_source'); tax0 = q('select * from int_taxon')
assert len(obs0) == 7124 and len(src0) == 99

# ---- concept resolution: reuse v1 decisions where the label was seen, else same rules as v1
seen = {(r.taxon_original): (r.taxon_key, r.key_rule, r.concept_key, r.concept_rule) for r in tax0.itertuples()}
cl = q('select taxon_key, candidate_name from taxonomy_candidate_links'); cl = cl[cl.candidate_name.notna()]
one = cl.groupby('taxon_key').candidate_name.nunique()
CONCEPT = {k: v.lower() for k, v in zip(cl.taxon_key, cl.candidate_name) if one[k] == 1}
MDD = set(CONCEPT.values())
SYN = {'gardnerycteris_crenulatum': 'gardnerycteris_crenulata', 'tonatia_silvicola': 'lophostoma_silvicola',
       'lophostoma_silvicolum': 'lophostoma_silvicola', 'micronycteris_brachyotis': 'lampronycteris_brachyotis',
       'artibeus_phaeotis': 'dermanura_phaeotis', 'artibeus_watsoni': 'dermanura_watsoni', 'vampyrops_helleri': 'platyrrhinus_helleri',
       'mimon_crenulatum': 'gardnerycteris_crenulata', 'vampyressa_nymphaea': 'vampyressa_nymphaea',
       'vampyrodes_caraccioloi': 'vampyrodes_caraccioli', 'micronycteris_megalotis': 'micronycteris_megalotis'}
def concept_of(k):
    if k in CONCEPT: return CONCEPT[k], 'mdd_single_candidate'
    if k in MDD: return k, 'mdd_accepted'
    if k in SYN: return SYN[k], 'manual_synonym'
    g, e = k.split('_', 1); stem = re.sub(r'(us|a|um|i|ii|is|e)$', '', e)
    hits = sorted({x for x in MDD if x.startswith(g + '_') and re.sub(r'(us|a|um|i|ii|is|e)$', '', x.split('_', 1)[1]) == stem})
    if len(hits) == 1: return hits[0], 'mdd_ending_variant'
    return k, 'literal_not_mdd_checked'
def resolve(label):
    if label in seen: return seen[label]
    s = re.sub(r'\s+', ' ', str(label).strip().lower().replace('_', ' '))
    t = s.split(' ')
    if len(t) < 2: return t[0], 'genus_only', None, None
    k = f'{t[0]}_{re.sub("[^a-z]", "", t[1])}'
    ck, cr = concept_of(k)
    return k, 'binomial', ck, cr

COLS = list(obs0.columns)
new_obs, new_src = [], []
def src(**kw): new_src.append(kw)
def row(**kw):
    d = {k: None for k in COLS}; d.update(kw)
    k, kr, ck, cr = resolve(d['taxon_original'])
    d.update(taxon_key=k, key_rule=kr, concept_key=ck, concept_rule=cr)
    d['layer_rel'] = d['layer_rank'] / (d['n_layers'] - 1) if d['n_layers'] and d['n_layers'] > 1 else None
    new_obs.append(d)

# ---- Bonaccorso 1979, Barro Colorado Island
bci = pd.read_csv(v2src / 'bonaccorso1979_bci.csv')
src(source_id='B:bonaccorso_bci', landscape_id='BCI', campaign_id='Bonaccorso_1971_1974', method='capture', tier='B',
    representation='ground_subcanopy_paired_nets', stack_group='Bonaccorso_1971_1974', relation='new landscape',
    record_unit='capture_record', effort_status='paired nets (one ground, one subcanopy per pair); per-stratum effort not reported; ground may include harp traps',
    layers='ground 0-3 m|subcanopy 3-12 m', origin_table='v2_sources/bonaccorso1979_bci.csv',
    original_gate='three consistent full-text extractions; no printed totals to check', citation='Bonaccorso 1979 Bull Florida State Mus Biol Sci 24(4):359-408',
    prior_exposure='none recorded in repo')
for r in bci.itertuples():
    for lay, rank, v, lo, hi in [('ground', 0, r.ground_count, 0, 3), ('subcanopy', 1, r.subcanopy_count, 3, 12)]:
        row(source_id='B:bonaccorso_bci', landscape_id='BCI', panel_id='pooled', method='capture', layer_native=lay, layer_rank=rank,
            n_layers=2, height_lo_m=lo, height_hi_m=hi, taxon_original=r.taxon_original, count=float(v),
            extra=json.dumps({'printed': r.label_printed, 'note': r.note if isinstance(r.note, str) else None}),
            origin_table='bonaccorso1979_bci.csv', origin_key=f'{r.table} p{r.page}' if pd.notna(r.page) else r.table, tier='B')
# ---- Rex et al. 2011 isotope channel
rex = pd.read_csv(ext / 'rex2011_external_heights.csv')
for (forest, season), g in rex.groupby(['forest', 'season']):
    sid = f'I:rex_{forest}_{season}'
    src(source_id=sid, landscape_id=forest, campaign_id=f'Rex2011_{forest}', method='stable_isotope', tier='I',
        representation='plant-food source height from tissue d13C (figure markers)', stack_group=f'Rex2011_{forest}_{season}',
        relation='new landscape, new observation channel', record_unit='height_m (food source); capture height in extra',
        effort_status='n/a (tissue samples per species in count)', layers='continuous height', origin_table='repo:isotope_transfer/external_heights.csv@87f5dfe',
        original_gate='approximate figure resolution; not blind', citation='https://doi.org/10.1017/S0266467411000022',
        prior_exposure='isotope_transfer analysis (rank transfer from capture inventory)')
    for r in g.itertuples():
        row(source_id=sid, landscape_id=forest, panel_id=season, period=season, method='stable_isotope', layer_native='food_source_height',
            layer_rank=None, n_layers=None, height_lo_m=float(r.food_m), height_hi_m=float(r.food_m), taxon_original=r.species,
            count=float(r.tissue_n), extra=json.dumps({'capture_height_m': float(r.capture_m)}), origin_table='external_heights.csv',
            origin_key=f'{forest}|{season}|{r.species}', tier='I')
# ---- screened sources this round (M / pending / duplicates), registered without rows
pend = pd.read_csv(v2src / 'pending_sources_20261221.csv')
for r in pend[~pend.disposition.str.startswith('ingested')].itertuples():
    src(source_id=f'M:{r.source_id}', landscape_id=None, campaign_id=r.source_id, method='capture' if 'acoustic' not in r.detail else 'acoustic',
        tier='M', representation=r.detail, stack_group=r.source_id, relation=r.disposition, record_unit='', effort_status='',
        layers='', origin_table='v2_sources/pending_sources_20261221.csv', original_gate=r.disposition, citation=f'{r.citation} {r.url if isinstance(r.url, str) else ""}'.strip(),
        prior_exposure='')

obs = pd.DataFrame(new_obs)[COLS]
obs['obs_id'] = range(int(obs0.obs_id.max()) + 1, int(obs0.obs_id.max()) + 1 + len(obs))
L = pd.DataFrame([('BCI', 'Panama', 'Mesoamerica', 9.15, -79.85, 'island reference (approximate)'),
                  ('La_Selva', 'Costa Rica', 'Mesoamerica', 10.43, -84.00, 'station reference (approximate)'),
                  ('Tiputini', 'Ecuador', 'South America', -0.64, -76.15, 'station reference (approximate)')],
                 columns=['landscape_id', 'country', 'region', 'lat', 'lon', 'coordinate_note'])
s = pd.DataFrame(new_src)
s = s.merge(obs.groupby('source_id').agg(obs_rows=('obs_id', 'size'), taxa=('concept_key', 'nunique')).reset_index(), how='left')
land_all = pd.concat([q('select * from int_landscape'), L])
s = s.merge(land_all[['landscape_id', 'country', 'region']], how='left')
obs.to_sql('int_layer_obs', c, if_exists='append', index=False)
s[list(src0.columns)].to_sql('int_source', c, if_exists='append', index=False)
L.to_sql('int_landscape', c, if_exists='append', index=False)
t = (obs.groupby(['taxon_original', 'taxon_key', 'key_rule', 'concept_key', 'concept_rule'], dropna=False)
        .agg(rows=('obs_id', 'size'), sources=('source_id', lambda x: ';'.join(sorted(set(x))))).reset_index())
fc = set(q('select taxon_key from species_feature_coverage').taxon_key)
t['in_frozen_208'] = t.taxon_key.isin(fc); t['note'] = None
t.loc[t.taxon_key.eq('tonatia_bidens') & t.sources.str.contains('bonaccorso'), 'note'] = 'Central American T. bidens = T. saurophila'
t.loc[t.taxon_key.eq('pteronotus_parnellii') & t.sources.str.contains('bonaccorso'), 'note'] = 'BCI population = P. mesoamericanus'
t.loc[t.taxon_key.eq('micronycteris_megalotis') & t.sources.str.contains('bonaccorso'), 'note'] = 'BCI population = M. microtis'
t[list(tax0.columns)].to_sql('int_taxon', c, if_exists='append', index=False)

# ---- trait layer
def norm_key(x):
    s_ = re.sub(r'\s+', '_', str(x).strip().lower())
    return re.sub(r'[^a-z_]', '', s_)
T = []
tsv = q('select taxon_key, source, source_field, numeric_value, concept_gate from trait_source_values where numeric_value is not null')
FIELD = {'AR': 'aspect_ratio', 'aspect.ratio': 'aspect_ratio', 'WL': 'wing_loading_N_m2', 'WL_N_m2': 'wing_loading_N_m2',
         'wing.loading': 'wing_loading_N_m2', 'mass': 'mass_g', 'body.mass': 'mass_g', 'mass_g_physical': 'mass_g',
         'forearm.length': 'forearm_mm', 'peak.f': 'peak_frequency_khz', 'PF': 'peak_frequency_khz', 'duration': 'call_duration_ms'}
EXTRA = {'regional_AR': 'aspect_ratio', 'Band': 'call_bandwidth_khz', 'LD3': 'digit3_mm', 'LD4': 'digit4_mm', 'LD5': 'digit5_mm',
         'FL': 'forearm_mm', 'det_fruit': 'diet_fruit_pct', 'det_inv': 'diet_invertebrate_pct', 'det_nect': 'diet_nectar_pct',
         'det_seed': 'diet_seed_pct', 'det_plantother': 'diet_plantother_pct', 'det_vend': 'diet_vert_endo_pct', 'det_vect': 'diet_vert_ecto_pct',
         'det_vfish': 'diet_fish_pct', 'det_vunk': 'diet_vert_unknown_pct', 'det_scav': 'diet_scavenge_pct'}
def trait_of(field):
    f = str(field)
    if f in EXTRA: return EXTRA[f]
    if f in ('n', 'ratio', 'vouchers', 'climate_cells', 'lograin_mean', 'lograin_sd', 'temp_mean', 'temp_sd', 'basilar_mm', 'cochlear_turns'):
        return 'raw:' + f
    for k, v in FIELD.items():
        if f == k or f.lower() == k.lower(): return v
    fl = f.lower()
    if 'aspect' in fl or fl in ('ar', 'functional_ar', 'conenna_ar'): return 'aspect_ratio'
    if 'loading' in fl or fl.endswith('_wl'): return 'wing_loading_N_m2'
    if 'forearm' in fl: return 'forearm_mm'
    if 'peak' in fl or fl.endswith('_pf'): return 'peak_frequency_khz'
    if 'mass' in fl: return 'mass_g'
    if 'duration' in fl: return 'call_duration_ms'
    return None
for r in tsv.itertuples():
    tr = trait_of(r.source_field)
    if tr: T.append(dict(taxon_key=r.taxon_key, trait=tr, value=r.numeric_value, source=f'db:{r.source}', field=r.source_field, gate=r.concept_gate))
con = pd.read_csv(ext / 'conenna_species.csv')
for r in con.itertuples():
    for col, tr in [('body.mass', 'mass_g'), ('forearm.length', 'forearm_mm'), ('aspect.ratio', 'aspect_ratio'), ('wing.loading', 'wing_loading_N_m2'),
                    ('peak.f', 'peak_frequency_khz'), ('duration', 'call_duration_ms')]:
        v = getattr(r, col.replace('.', '_'), None) if False else con.loc[r.Index, col]
        if pd.notna(v): T.append(dict(taxon_key=norm_key(r.species), trait=tr, value=float(v), source='repo:conenna_species@2659578', field=col, gate=None))
ms = pd.read_csv(ext / 'measured_species.csv')
for r in ms.itertuples():
    T.append(dict(taxon_key=norm_key(r.species), trait='aspect_ratio', value=float(r.AR), source='repo:measured_species@a4c2ef7', field='AR', gate=None))
    T.append(dict(taxon_key=norm_key(r.species), trait='wing_loading_N_m2', value=float(r.WL_N_m2), source='repo:measured_species@a4c2ef7', field='WL_N_m2', gate=None))
mf = pd.read_csv(ext / 'macro_foraging_wings_species.csv')
for r in mf.itertuples():
    for col, tr in [('AR', 'aspect_ratio'), ('WL_N_m2', 'wing_loading_N_m2'), ('mass_g_physical', 'mass_g')]:
        T.append(dict(taxon_key=norm_key(r.id), trait=tr, value=float(getattr(r, col)), source='repo:macro_foraging_wings@5799ff9', field=col, gate=None))
for tab, kcol, cols in [('v5_nigeria_net_taxa_traits', 'taxon_original', [('forearm_mm', 'forearm_mm')]),
                        ('v7_hodgkison_traits', 'taxon_original', [('mass_kg', 'mass_kg')]),
                        ('macro_palanan2017_audit', 'taxon_original', [('body_mass_g', 'mass_g'), ('wing_loading_N_m2', 'wing_loading_N_m2'), ('aspect_ratio', 'aspect_ratio')]),
                        ('v4_tai_traits', 'taxon_original', [('forearm_mm', 'forearm_mm')])]:
    d = q(f'select * from {tab}')
    for r in d.itertuples():
        for col, tr in cols:
            v = getattr(r, col)
            if pd.notna(v):
                val, trn = (float(v) * 1000, 'mass_g') if tr == 'mass_kg' else (float(v), tr)
                T.append(dict(taxon_key=norm_key(' '.join(str(getattr(r, kcol)).split()[:2])), trait=trn, value=val, source=f'db:{tab}', field=col, gate=None))
T = pd.DataFrame(T)
T['concept_key'] = [concept_of(k)[0] if '_' in k else None for k in T.taxon_key]
T = T.drop_duplicates(['concept_key', 'trait', 'source', 'value'])
T.to_sql('int_trait', c, index=False)
PRIORITY = ['db:', 'repo:measured_species', 'repo:macro_foraging_wings', 'repo:conenna_species']
def prio(s_):
    for i, p in enumerate(PRIORITY):
        if s_.startswith(p): return i
    return len(PRIORITY)
T['prio'] = T.source.map(prio)
W = (T.sort_values('prio').groupby(['concept_key', 'trait']).agg(value=('value', 'median'), n_sources=('source', 'nunique'),
     first_source=('source', 'first')).reset_index())
Wv = W.pivot(index='concept_key', columns='trait', values='value')
Wv.columns = [f'{x}' for x in Wv.columns]
Wv = Wv.reset_index()
Wv.to_sql('int_trait_wide', c, index=False)
attr = mf[['id', 'foraging_stratum', 'family']].rename(columns={'id': 'taxon_key'})
attr['concept_key'] = [concept_of(k)[0] for k in attr.taxon_key]
attr['source'] = 'repo:macro_foraging_wings@5799ff9 (literature-coded foraging stratum)'
attr.to_sql('int_species_attribute', c, index=False)
c.execute('drop view if exists int_default_frame')
c.execute("create view int_default_frame as select * from int_layer_obs where tier in ('A','A+','B','C','I')")
assert c.execute('pragma integrity_check').fetchone()[0] == 'ok'
c.commit()
allc = set(q("select distinct concept_key from int_layer_obs where tier in ('A','A+','B','C','I') and concept_key is not null").concept_key)
cov = {t_: len(allc & set(Wv.loc[Wv[t_].notna(), 'concept_key'])) for t_ in Wv.columns if t_ != 'concept_key'}
print(json.dumps({'new_obs': len(obs), 'new_sources': len(s), 'concepts_in_frame': len(allc), 'trait_rows': len(T),
                  'trait_coverage_of_frame_concepts': cov}, indent=1))
