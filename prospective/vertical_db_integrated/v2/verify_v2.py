"""Readback for v2 additions. Usage: python verify_v2.py V1.sqlite V2.sqlite EXT_DIR V2_SOURCES_DIR"""
import sqlite3, sys
import pandas as pd, numpy as np
v1, v2, ext, vs = sys.argv[1:5]
a = sqlite3.connect(v1); b = sqlite3.connect(v2)
o1 = pd.read_sql('select * from int_layer_obs order by obs_id', a)
o2 = pd.read_sql('select * from int_layer_obs order by obs_id', b)
checks = []
def ok(n, cond, d=''): checks.append(dict(check=n, passed=bool(cond), detail=str(d)))
same = o2[o2.obs_id <= o1.obs_id.max()].reset_index(drop=True)
try:
    pd.testing.assert_frame_equal(same, o1, check_dtype=False); eq = True
except AssertionError as e:
    eq = False; print(str(e)[:500])
ok('v1_rows_unchanged', eq, f'{len(o1)} rows compared cell by cell')
for t in ['int_source', 'int_taxon', 'int_landscape']:
    n1 = pd.read_sql(f'select count(*) n from {t}', a).n[0]; n2 = pd.read_sql(f'select count(*) n from {t}', b).n[0]
    ok(f'{t}_appended_only', n2 >= n1, f'{n1} -> {n2}')
bci = pd.read_csv(f'{vs}/bonaccorso1979_bci.csv')
g = o2[o2.source_id == 'B:bonaccorso_bci'].groupby('layer_native')['count'].sum()
ok('bci_ground_equals_source', g['ground'] == bci.ground_count.sum(), f"ground {g['ground']} subcanopy {g['subcanopy']}")
ok('bci_subcanopy_equals_source', g['subcanopy'] == bci.subcanopy_count.sum(), '')
ok('bci_rows', (o2.source_id == 'B:bonaccorso_bci').sum() == 2 * len(bci), (o2.source_id == 'B:bonaccorso_bci').sum())
rex = pd.read_csv(f'{ext}/rex2011_external_heights.csv')
r = o2[o2.source_id.str.startswith('I:rex')]
ok('rex_rows', len(r) == len(rex), f'{len(r)} vs {len(rex)}')
ok('rex_heights_equal', np.allclose(np.sort(r.height_lo_m.values), np.sort(rex.food_m.values), equal_nan=True), '')
ok('rex_tissues_equal', r['count'].sum() == rex.tissue_n.sum(), int(rex.tissue_n.sum()))
ok('no_duplicate_cells', not o2.duplicated(['source_id', 'panel_id', 'station', 'period', 'layer_native', 'taxon_original']).any(), '')
tr = pd.read_sql('select * from int_trait', b)
ok('trait_values_finite', np.isfinite(tr.value).all(), len(tr))
ok('integrity', b.execute('pragma integrity_check').fetchone()[0] == 'ok', '')
res = pd.DataFrame(checks); print(res.to_string())
res.to_csv(v2.replace('.sqlite', '_verify.csv'), index=False)
sys.exit(0 if res.passed.all() else 1)
