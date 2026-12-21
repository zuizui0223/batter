"""Readback for v4. Usage: python verify_v4.py V3.sqlite V4.sqlite EXT_DIR"""
import sqlite3, sys, json, zipfile, tempfile
import pandas as pd, numpy as np
v3, v4, ext = sys.argv[1:4]
a = sqlite3.connect(v3); b = sqlite3.connect(v4)
checks = []
def ok(n, cond, d=''): checks.append(dict(check=n, passed=bool(cond), detail=str(d)))
for t, key in [('int_layer_obs', 'obs_id'), ('int_source', None), ('int_taxon', None), ('int_trait', None), ('int_species_attribute', None)]:
    x = pd.read_sql(f'select * from {t}', a); y = pd.read_sql(f'select * from {t}', b).head(len(x))
    try:
        pd.testing.assert_frame_equal(x.reset_index(drop=True), y.reset_index(drop=True), check_dtype=False); eq = True
    except AssertionError:
        eq = False
    ok(f'{t}_v3_rows_unchanged', eq, f'{len(x)} rows')
for t in ['int_guild_concept', 'int_trait_wide_v3', 'int_hodgkison_morphology', 'int_heldforest_prior_evidence']:
    ok(f'{t}_kept', pd.read_sql(f'select count(*) n from {t}', a).n[0] == pd.read_sql(f'select count(*) n from {t}', b).n[0], '')
o = pd.read_sql('select * from int_layer_obs', b)
sw = pd.read_csv(f'{ext}/swiss_gap.csv'); g = o[o.source_id == 'A2:aargau_gap_ground']
ok('aargau_gap_equals_source', g['count'].sum() == sw[sw.exact].gap_low.sum() and len(g) == sw.exact.sum(), f'{len(g)} taxa, {g["count"].sum()}')
coh = o[o.source_id == 'A:acoustic_Aargau'].pivot_table(index='taxon_key', columns='layer_native', values='count', aggfunc='sum')
swx = sw[sw.exact].assign(k=sw.taxon.str.lower().str.replace(' ', '_')).set_index('k')
m = coh.join(swx[['closed_low', 'closed_high']], how='inner')
ok('aargau_closed_cells_equal_cohort', (m.lower == m.closed_low).all() and (m.upper == m.closed_high).all(), f'{len(m)} taxa compared')
vp = pd.DataFrame(json.load(open(f'{ext}/VP10_INPUT.json'))['germany']); g = o[o.source_id == 'A2:bavarian_above_canopy']
ok('bavarian_above_equals_source', g[g.layer_native == 'above_canopy']['count'].sum() == vp.upper.sum() and g[g.layer_native == 'ground']['count'].sum() == vp.lower.sum(), f'{len(g)} rows')
bv = o[o.source_id == 'A2:profiles_Bavarian']; bg = bv[bv.layer_native == 'ground'].groupby('taxon_key')['count'].sum()
vg = vp.set_index('species').lower
ok('bavarian_ground_matches_native_view', all(bg.get(k, np.nan) == v for k, v in vg.items() if k in bg.index), 'VP9 ground counts vs profiles_Bavarian ground')
fp = pd.read_sql('select * from int_flight_positions', b)
x3 = o[o.tier == 'X3']
ok('array_points_equal', x3['count'].sum() == len(fp) == 15346, f'{len(fp)} positions, {len(x3)} site x taxon rows')
ok('no_duplicate_cells', not o.duplicated(['source_id', 'panel_id', 'station', 'period', 'layer_native', 'taxon_original']).any(), '')
d4 = pd.read_sql('select * from int_default_frame_v4', b)
ok('default_frame_unchanged', (d4.landscape_id.nunique(), d4.concept_key.nunique(), d4.source_id.nunique(), len(d4)) == (47, 312, 61, 3373), '47 / 312 / 61 / 3373')
tw = pd.read_sql('select * from int_trait_wide_v4', b)
ok('trait_wide_unique', tw.concept_key.is_unique, len(tw))
ok('integrity', b.execute('pragma integrity_check').fetchone()[0] == 'ok', '')
r = pd.DataFrame(checks); print(r.to_string()); r.to_csv(v4.replace('.sqlite', '_verify.csv'), index=False)
sys.exit(0 if r.passed.all() else 1)
