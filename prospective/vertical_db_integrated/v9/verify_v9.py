"""Readback for v9. Usage: python verify_v9.py V8.sqlite V9.sqlite"""
import sqlite3, sys
import pandas as pd, numpy as np
a = sqlite3.connect(sys.argv[1]); b = sqlite3.connect(sys.argv[2])
checks = []
def ok(n, cond, d=''): checks.append(dict(check=n, passed=bool(cond), detail=str(d)))
tabs = [r[0] for r in a.execute("select name from sqlite_master where type='table' order by name")]
APPENDED = {'int_layer_obs', 'int_source', 'int_taxon', 'int_landscape'}
bad = []
for t in tabs:
    x = pd.read_sql(f'select * from "{t}"', a)
    y = pd.read_sql(f'select * from "{t}"', b)
    if t in APPENDED:
        y = y.head(len(x))
    elif len(x) != len(y):
        bad.append(t); continue
    try:
        pd.testing.assert_frame_equal(x.reset_index(drop=True), y.reset_index(drop=True), check_dtype=False)
    except AssertionError:
        bad.append(t)
ok('all_v8_tables_unchanged', not bad, f'{len(tabs)} tables compared; differing: {bad}')
for v in ['int_default_frame', 'int_default_frame_v3', 'int_default_frame_v4']:
    x = pd.read_sql(f'select * from {v}', a); y = pd.read_sql(f'select * from {v}', b)
    try:
        pd.testing.assert_frame_equal(x, y, check_dtype=False); eq = True
    except AssertionError:
        eq = False
    ok(f'{v}_content_equals_v8', eq, f'{len(x)} rows')
o = pd.read_sql('select * from int_layer_obs where obs_id > 7478', b)
q = lambda s: pd.read_sql(s, b)
mg = q('select * from int_mulanje_group_counts_v6')
g = o[o.source_id == 'Bg:mulanje_groups'].groupby(['taxon_original', 'layer_native'])['count'].sum()
ok('mulanje_groups_equal_source', g[('group:fruit_bats', 'ground')] == mg.fruit_ground.sum() and g[('group:fruit_bats', 'canopy')] == mg.fruit_canopy.sum()
   and g[('group:animal_bats', 'ground')] == mg.animal_ground.sum() and g[('group:animal_bats', 'canopy')] == mg.animal_canopy.sum(), dict(g))
mb = q('select * from int_mulanje_fruit_bounds_v6'); m = o[o.source_id == 'Bb:mulanje_fruit']
ok('mulanje_bounds_equal_source', m[m.layer_native == 'canopy'].count_lo.sum() == mb.upper_min.sum() and m[m.layer_native == 'canopy'].count_hi.sum() == mb.upper_max.sum()
   and m[m.layer_native == 'ground'].count_lo.sum() == mb.lower_min.sum() and m[m.layer_native == 'ground'].count_hi.sum() == mb.lower_max.sum(), f'{len(m)} rows')
du = q('select * from int_duco_partial_bounds_v5'); d = o[o.source_id == 'Bb:duco2023']
up = d[d.layer_native == 'upper'].set_index(['panel_id', 'taxon_original']); lo = d[d.layer_native == 'lower'].set_index(['panel_id', 'taxon_original'])
ok('duco_bounds_consistent', (up.count_lo + lo.count_hi == du.set_index(['habitat', 'taxon_original']).total.reindex(up.index)).all()
   and (up.count_hi + lo.count_lo == du.set_index(['habitat', 'taxon_original']).total.reindex(up.index)).all(), f'{len(d)} rows')
sb = q('select * from int_simandou_bounds_v6'); s = o[o.source_id == 'Bb:simandou_bounds']
ok('simandou_bounds_equal_source', len(s) == len(sb) and s.count_lo.sum() == sb.min_count.sum() and s.count_hi.sum() == sb.max_count.sum(), f'{len(s)} cells')
t0 = q("select * from int_layer_obs where source_id='B:tanshi2021'"); t1 = o[o.source_id == 'B:tanshi2021_effort']
ok('tanshi_effort_counts_equal_original', len(t0) == len(t1) and t0['count'].sum() == t1['count'].sum(), f"{int(t1['count'].sum())} captures")
n19 = q('select * from int_nigeria_canopy_only_v7')
ok('tanshi2019_equal_source', o[o.source_id == 'C:tanshi2019_canopy_only']['count'].sum() == n19.canopy_count.sum(), int(n19.canopy_count.sum()))
pp = q('select * from int_polillo_effort_comparison_v7'); p = o[o.source_id == 'A2:polillo_panels_effort'].groupby('layer_native')['count'].sum()
ok('polillo_equal_source', p['ground'] == pp.ground.sum() and p['subcanopy'] == pp.subcanopy.sum() and p['tunnel'] == pp.tunnel.sum(), dict(p))
d9 = q('select * from int_default_frame_v9')
ok('default_v9_one_representation_per_campaign', not d9.source_id.isin(['B:tanshi2021', 'C:simandou']).any(), '')
ok('default_v9_no_duplicate_cells', not d9.duplicated(['source_id', 'panel_id', 'station', 'period', 'layer_native', 'taxon_original']).any(), len(d9))
sc = q('select * from int_species_current')
ok('species_current_unique', sc.concept_key.is_unique, f"{len(sc)} concepts -> {sc.current_key.nunique()} current keys")
ok('integrity', b.execute('pragma integrity_check').fetchone()[0] == 'ok', '')
r = pd.DataFrame(checks); print(r.to_string()); r.to_csv(sys.argv[2].replace('.sqlite', '_verify.csv'), index=False)
sys.exit(0 if r.passed.all() else 1)
