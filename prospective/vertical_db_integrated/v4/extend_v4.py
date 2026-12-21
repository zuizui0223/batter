"""Integrated DB v4 = v3 (canonical v2 + guild + Hodgkison + held-forest prior) + what the exhaustive repo scan found
outside the integrated tables.

Usage: python extend_v4.py INTEGRATED_V3.sqlite EXT_DIR SCAN_REGISTRY.tsv OUTPUT_V4.sqlite

Additions (no v1-v3 row changed):
  int_trait            + old-DB lineage trait tables (batter_vertical_db_v4.sqlite, blob 6ce7eb1): conenna_traits (915 spp),
                         traits_long (phylacine 1,179 spp mass/diet; castillo/silva digits; foraging traits), map_species
                         (1,141 spp: AR, WL, digit ratios LD3_FL/LD5_FL, EO, CD, diet)
  int_trait_wide_v4    one row per concept; v2 values first, then v4 sources (source of each value kept in int_trait)
  int_species_attribute + map_strategy (1,035 IUCN-coded strata) and foraging_strategy (154)
  int_layer_obs        + A2:aargau_gap_ground (swiss.csv, gap ground detectors, same campaign as Aargau)
                       + A2:bavarian_above_canopy (VP10 Germany rows: ground vs above-canopy position 5, Bavarian Forest)
                       + X3:barre_array_<site> (3D acoustic array, French solar parks/controls 2022; site x taxon summary)
  int_flight_positions raw 15,346 3D positions (x, y, z) from the same array table
  int_repo_scan        registry of the 265 species x layer tables found by the exhaustive scan, with a heuristic status
"""
import sqlite3, sys, re, json, shutil, zipfile, io, tempfile
from pathlib import Path
import pandas as pd, numpy as np

v3, ext, scan, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
assert not out.exists()
shutil.copy(v3, out)
c = sqlite3.connect(out)
q = lambda s: pd.read_sql(s, c)
n_obs0 = q('select count(*) n from int_layer_obs').n[0]; assert n_obs0 == 7263
obs0 = q('select * from int_layer_obs'); COLS = list(obs0.columns)
tax = q('select * from int_taxon')
cl = q('select taxon_key, candidate_name from taxonomy_candidate_links'); cl = cl[cl.candidate_name.notna()]
one = cl.groupby('taxon_key').candidate_name.nunique()
CONCEPT = {k: v.lower() for k, v in zip(cl.taxon_key, cl.candidate_name) if one[k] == 1}
MDD = set(CONCEPT.values())
seen = {}
for r in tax.dropna(subset=['taxon_key', 'concept_key']).itertuples():
    seen.setdefault(r.taxon_key, r.concept_key)
def concept_of(k):
    if not isinstance(k, str) or '_' not in k: return None
    if k in seen: return seen[k]
    if k in CONCEPT: return CONCEPT[k]
    if k in MDD: return k
    g, e = k.split('_', 1); stem = re.sub(r'(us|a|um|i|ii|is|e)$', '', e)
    hits = sorted({x for x in MDD if x.startswith(g + '_') and re.sub(r'(us|a|um|i|ii|is|e)$', '', x.split('_', 1)[1]) == stem})
    return hits[0] if len(hits) == 1 else k
def nkey(x):
    m = re.match(r'^([A-Za-z]+)[ _]+([a-z]+)', str(x).strip())
    return f'{m.group(1).lower()}_{m.group(2).lower()}' if m else None

# ---- old-DB lineage
z = zipfile.ZipFile(ext / 'batter_vertical_db_v4.sqlite.zip')
tmp = tempfile.NamedTemporaryFile(suffix='.sqlite', delete=False); tmp.write(z.read('batter_vertical_db_v4.sqlite')); tmp.close()
old = sqlite3.connect(tmp.name)
oq = lambda s: pd.read_sql(s, old)
T = []
ct = oq('select * from conenna_traits')
for r in ct.itertuples(index=False):
    d = r._asdict() if hasattr(r, '_asdict') else dict(zip(ct.columns, r))
for _, r in ct.iterrows():
    k = nkey(r['species']) or nkey(r['Binomial2019'])
    for col, tr in [('body.mass', 'mass_g'), ('forearm.length', 'forearm_mm'), ('aspect.ratio', 'aspect_ratio'), ('wing.loading', 'wing_loading_N_m2'),
                    ('peak.f', 'peak_frequency_khz'), ('duration', 'call_duration_ms')]:
        if pd.notna(r[col]):
            T.append(dict(taxon_key=k, trait=tr, value=float(r[col]), source='olddb:conenna_traits', field=col, gate=None))
TL = {'body_mass': 'mass_g', 'diet_invertebrate': 'diet_invertebrate_pct', 'diet_plant': 'diet_plant_pct', 'diet_vertebrate': 'diet_vertebrate_pct',
      'digit3_length': 'digit3_mm', 'digit4_length': 'digit4_mm', 'digit5_length': 'digit5_mm', 'forearm_length': 'forearm_mm',
      'aspect_ratio': 'aspect_ratio', 'peak_frequency': 'peak_frequency_khz', 'call_bandwidth': 'call_bandwidth_khz', 'call_duration': 'call_duration_ms',
      'wing_loading': 'wing_loading_N_m2'}
tl = oq('select * from traits_long')
for r in tl.itertuples():
    tr = TL.get(r.trait)
    if tr and pd.notna(r.value):
        v = float(r.value)
        if tr.startswith('diet_') and r.source_id == 'phylacine_traits' and v <= 1.0001:
            v = v * 100
        T.append(dict(taxon_key=nkey(r.species), trait=tr, value=v, source=f'olddb:traits_long:{r.source_id}', field=r.trait, gate=None))
ms = oq('select * from map_species')
for r in ms.itertuples():
    for col, tr, scale in [('AR', 'aspect_ratio', 1), ('WL_N_m2', 'wing_loading_N_m2', 1), ('LD3_FL', 'digit3_over_forearm', 1), ('LD5_FL', 'digit5_over_forearm', 1),
                           ('EO', 'raw:EO', 1), ('CD', 'raw:CD', 1), ('diet_plant', 'diet_plant_pct', 100), ('diet_vertebrate', 'diet_vertebrate_pct', 100),
                           ('diet_invertebrate', 'diet_invertebrate_pct', 100)]:
        v = getattr(r, col)
        if v is not None and pd.notna(v):
            T.append(dict(taxon_key=nkey(r.species), trait=tr, value=float(v) * scale, source='olddb:map_species', field=col, gate=None))
T = pd.DataFrame(T).dropna(subset=['taxon_key'])
T['concept_key'] = T.taxon_key.map(concept_of)
T = T.drop_duplicates(['concept_key', 'trait', 'source', 'value'])
T.to_sql('int_trait', c, if_exists='append', index=False)
allT = q('select * from int_trait')
PRI = ['db:', 'repo:measured_species', 'repo:macro_foraging_wings', 'repo:conenna_species', 'olddb:traits_long', 'olddb:conenna_traits', 'olddb:map_species']
def prio(s_):
    for i, p in enumerate(PRI):
        if str(s_).startswith(p): return i
    return len(PRI)
allT['prio'] = allT.source.map(prio)
best = allT.sort_values('prio').groupby(['concept_key', 'trait']).first().reset_index()
W = best.pivot(index='concept_key', columns='trait', values='value').reset_index()
WS = best.pivot(index='concept_key', columns='trait', values='source').add_suffix('__source').reset_index()
W.merge(WS, on='concept_key').to_sql('int_trait_wide_v4', c, index=False)
# ---- strata attributes
mst = oq('select species, iucn, stratum, family, genus from map_strategy')
mst['taxon_key'] = mst.species.map(nkey); mst['concept_key'] = mst.taxon_key.map(concept_of)
mst['foraging_stratum'] = mst.stratum; mst['source'] = 'olddb:map_strategy (IUCN-coded foraging stratum)'
fs = oq('select species, foraging_stratum from foraging_strategy')
fs['taxon_key'] = fs.species.map(nkey); fs['concept_key'] = fs.taxon_key.map(concept_of); fs['family'] = None
fs['source'] = 'olddb:foraging_strategy (reported strategy)'
cols = list(q('select * from int_species_attribute limit 1').columns)
pd.concat([mst, fs])[cols].to_sql('int_species_attribute', c, if_exists='append', index=False)

# ---- new observation rows
new, src = [], []
def row(**kw):
    d = {k: None for k in COLS}; d.update(kw)
    k = d.get('taxon_key') or nkey(d['taxon_original'])
    d['taxon_key'] = k; d['key_rule'] = d.get('key_rule') or 'binomial'
    d['concept_key'] = concept_of(k); d['concept_rule'] = 'v4_registry_or_mdd'
    d['layer_rel'] = d['layer_rank'] / (d['n_layers'] - 1) if d.get('n_layers') and d['n_layers'] > 1 else None
    new.append(d)
sw = pd.read_csv(ext / 'swiss_gap.csv')
src.append(dict(source_id='A2:aargau_gap_ground', landscape_id='Aargau', campaign_id='acoustic_Aargau', method='acoustic', tier='A2',
    representation='gap ground detectors (third microhabitat)', stack_group='acoustic_Aargau', relation='same campaign, extra microhabitat panel',
    record_unit='archive acoustic unit (as cohort)', effort_status='nominal equal (as cohort)', layers='gap_ground',
    origin_table='repo:structure_height_transfer/swiss.csv@be8a23b', original_gate='closed_low/closed_high equal the cohort cells; gap_low new',
    citation='https://doi.org/10.1002/ece3.1296', prior_exposure='structure_height_transfer'))
for r in sw.itertuples():
    if r.exact:
        row(source_id='A2:aargau_gap_ground', landscape_id='Aargau', panel_id='gap', method='acoustic', layer_native='gap_low', layer_rank=0,
            n_layers=1, taxon_original=r.taxon, count=float(r.gap_low), origin_table='swiss.csv', origin_key=r.taxon, tier='A2')
vp = json.load(open(ext / 'VP10_INPUT.json'))['germany']
src.append(dict(source_id='A2:bavarian_above_canopy', landscape_id='Bavarian', campaign_id='acoustic_Bavarian', method='acoustic', tier='A2',
    representation='ground (position 1) vs above canopy (position 5)', stack_group='acoustic_Bavarian', relation='same campaign; cohort used position 4',
    record_unit='detection minute', effort_status='nominal equal', layers='ground|above_canopy', origin_table='repo:VP10_INPUT.json@dfa6ebd (germany)',
    original_gate='VP9 primary rows; total includes positions not listed', citation='https://doi.org/10.1016/j.foreco.2013.06.043', prior_exposure='VP9/VP10'))
for r in vp:
    for lay, rank, v in [('ground', 0, r['lower']), ('above_canopy', 1, r['upper'])]:
        row(source_id='A2:bavarian_above_canopy', landscape_id='Bavarian', panel_id='pooled', method='acoustic', layer_native=lay, layer_rank=rank,
            n_layers=2, taxon_original=r['species'], taxon_key=r['species'], count=float(v), extra=json.dumps({'total_all_positions': r['total']}),
            origin_table='VP10_INPUT.json', origin_key=r['species'], tier='A2')
ap = oq('select * from array_positions')
known = set(q("select distinct taxon_key from int_layer_obs where taxon_key like '%\\_%' escape '\\'").taxon_key) | set(allT.taxon_key.dropna())
def code_key(code):
    g, e = code[:3].lower(), code[3:].lower()
    hits = sorted({k for k in known if k.split('_')[0].startswith(g) and k.split('_', 1)[1].startswith(e)})
    return hits[0] if len(hits) == 1 else None
codes = {cd: code_key(cd) for cd in ap.taxon_code.unique()}
ap['taxon_key'] = ap.taxon_code.map(codes)
ap['concept_key'] = ap.taxon_key.map(concept_of)
ap.to_sql('int_flight_positions', c, index=False)
for site, g in ap.groupby('site'):
    sid = f'X3:barre_array_{site}'
    src.append(dict(source_id=sid, landscape_id=None, campaign_id='Barre2024_solar_arrays', method='acoustic_3d_array', tier='X3',
        representation='3D flight positions (site x taxon summary: n points, z quartiles)', stack_group=f'Barre2024_{site}',
        relation='non-forest (photovoltaic park or control); not a forest stratum', record_unit='localised call position',
        effort_status='one night per site', layers='continuous z (m)', origin_table='olddb:array_positions (barre_source.csv)',
        original_gate='non-forest 3D tracks', citation='Barré et al. (barre_source.csv artifact 16023637105)', prior_exposure='3D array analyses'))
    for code, gg in g.groupby('taxon_code'):
        row(source_id=sid, landscape_id=None, panel_id=str(gg.site_type.iloc[0]), station=site, period=str(gg.date.iloc[0]), method='acoustic_3d_array',
            layer_native='z_quartiles', layer_rank=None, n_layers=None, height_lo_m=float(gg.z_m.quantile(.25)), height_hi_m=float(gg.z_m.quantile(.75)),
            taxon_original=code, taxon_key=codes.get(code), count=float(len(gg)),
            extra=json.dumps({'median_z_m': float(gg.z_m.median()), 'tracks': int(gg.track.nunique()), 'guild': gg.guild.iloc[0]}),
            origin_table='array_positions', origin_key=f'{site}|{code}', tier='X3')
O = pd.DataFrame(new)[COLS]
O['obs_id'] = range(int(obs0.obs_id.max()) + 1, int(obs0.obs_id.max()) + 1 + len(O))
O.to_sql('int_layer_obs', c, if_exists='append', index=False)
S = pd.DataFrame(src)
S = S.merge(O.groupby('source_id').agg(obs_rows=('obs_id', 'size'), taxa=('concept_key', 'nunique')).reset_index(), how='left')
S = S.merge(q('select landscape_id, country, region from int_landscape').drop_duplicates('landscape_id'), how='left')
S[list(q('select * from int_source limit 1').columns)].to_sql('int_source', c, if_exists='append', index=False)
t2 = (O.groupby(['taxon_original', 'taxon_key', 'key_rule', 'concept_key', 'concept_rule'], dropna=False)
        .agg(rows=('obs_id', 'size'), sources=('source_id', lambda x: ';'.join(sorted(set(x))))).reset_index())
t2['in_frozen_208'] = t2.taxon_key.isin(set(q('select taxon_key from species_feature_coverage').taxon_key)); t2['note'] = None
t2[list(tax.columns)].to_sql('int_taxon', c, if_exists='append', index=False)
# ---- scan registry
R = pd.read_csv(scan, sep='\t')
def status(r):
    p = r.table
    if any(s in p for s in ['swiss.csv', 'VP10_INPUT', 'batter_vertical_db_v4.sqlite']): return 'added_or_used_in_v4'
    if re.search(r'vertical_db_expansion|bat_vertical_db/|association_review|resource_synthesis|new_tables|species_context|intake_counts|original_recovery|integrated_3d_sdm|exp_|aux_', p):
        return 'source_table_already_in_int'
    if re.search(r'batter_vertical_db_v[1-3]|field_inventory|layer_counts|capture_inventory|capture_row_support|multistratum|selection_audit|panel\.csv|records\.csv', p):
        return 'older_copy_of_cohort_tables'
    if re.search(r'result|output|predict|score|audit|receipt|summary|null|LEDGER|LOCK|ledger|\.json#', p): return 'derived_analysis_output'
    return 'derived_or_copy_checked_by_species_overlap'
R['status_v4'] = R.apply(status, axis=1)
R[['table', 'branch', 'oid', 'n_rows', 'n_species', 'best', 'cov_best', 'cov_any', 'status_v4']].to_sql('int_repo_scan', c, index=False)
c.execute('drop view if exists int_default_frame_v4')
c.execute("create view int_default_frame_v4 as select o.*, g.guild as guild_v3, g.status as guild_status_v3 from int_layer_obs o left join int_guild_concept g using(concept_key) where o.tier in ('A','A+','B','C','I')")
assert c.execute('pragma integrity_check').fetchone()[0] == 'ok'
c.commit()
fr = q("select distinct concept_key, tier from int_default_frame_v4 where concept_key is not null")
A = set(fr[fr.tier == 'A'].concept_key); allc = set(fr.concept_key)
w2 = q('select * from int_trait_wide').set_index('concept_key'); w4 = q('select * from int_trait_wide_v4').set_index('concept_key')
cov = []
for t_ in ['aspect_ratio', 'wing_loading_N_m2', 'mass_g', 'forearm_mm', 'peak_frequency_khz', 'call_duration_ms', 'digit3_mm', 'digit3_over_forearm', 'diet_plant_pct', 'diet_fruit_pct']:
    h2 = set(w2.index[w2[t_].notna()]) if t_ in w2 else set(); h4 = set(w4.index[w4[t_].notna()]) if t_ in w4 else set()
    cov.append(dict(trait=t_, v2_all=len(allc & h2), v4_all=len(allc & h4), v2_outside_cohort=len((allc - A) & h2), v4_outside_cohort=len((allc - A) & h4)))
cov = pd.DataFrame(cov)
print(cov.to_string())
print(json.dumps({'new_obs': len(O), 'new_sources': len(S), 'trait_rows_added': len(T), 'flight_positions': len(ap),
                  'array_codes_mapped': sum(v is not None for v in codes.values()), 'array_codes': len(codes),
                  'scan_registry': R.status_v4.value_counts().to_dict()}, indent=1))
cov.to_csv(str(out).replace('.sqlite', '_trait_coverage.csv'), index=False)
