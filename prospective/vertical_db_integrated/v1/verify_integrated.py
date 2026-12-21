"""Read back every int_* source against its origin table. Usage: python verify_integrated.py INTEGRATED.sqlite EXT_DIR"""
import sqlite3, sys, json
import pandas as pd, numpy as np
c = sqlite3.connect(sys.argv[1]); ext = sys.argv[2]
q = lambda s: pd.read_sql(s, c)
o = q('select * from int_layer_obs')
checks = []
def ok(name, cond, detail=''):
    checks.append(dict(check=name, passed=bool(cond), detail=str(detail)))

# Tier A equals the v6 working view, landscape by landscape
v6 = q('select landscape_id, method, sum(count) n, count(*) k from v6_retrospective_binary group by 1,2')
a = o[o.tier == 'A'].groupby(['landscape_id', 'method']).agg(n=('count', 'sum'), k=('obs_id', 'size')).reset_index()
m = v6.merge(a, on=['landscape_id', 'method'], suffixes=('_v6', '_int'))
ok('tierA_rows_and_counts_equal_v6', len(m) == len(v6) and (m.k_v6 == m.k_int).all() and np.allclose(m.n_v6, m.n_int), f'{len(m)} landscape-method units; {int(m.k_int.sum())} cells')
# native views
nat = q('select view_id, count(*) k, sum(count) n from native_observations group by 1')
for r in nat.itertuples():
    sid = ('B:' if r.view_id == 'san_rafael_4' else 'A2:') + r.view_id
    g = o[o.source_id == sid]
    ok(f'native_{r.view_id}', len(g) == r.k and np.isclose(g['count'].sum(), r.n), f'{len(g)} rows, sum {g["count"].sum()}')
# simple origin tables
for sid, table, expect_rows in [('A2:salto_three_layers', 'exp_capture_native_additions', None), ('A2:cistrone_plots', 'exp_cistrone_bat_native', None),
                                ('B:yurubi', 'aux_yurubi', 14), ('B:menzel', 'aux_menzel', 10), ('B:tanshi2021', 'v5_nigeria_source_counts', 72),
                                ('C:whybird', 'aux_whybird', 14), ('C:gonzalez_makiling', 'exp_makiling_presence', 39),
                                ('B:andreozzi', 'aux_andreozzi_composition', 130)]:
    n = q(f'select count(*) n from {table}').n[0]
    g = o[o.source_id == sid]
    ok(f'{sid}_rows', len(g) == (expect_rows or n), f'{len(g)} vs {(expect_rows or n)}')
f = q('select landscape_id, sum(count) n, count(*) k from v7_francis_historical group by 1')
for r in f.itertuples():
    g = o[o.source_id == f'B:francis_{r.landscape_id}']
    ok(f'francis_{r.landscape_id}', len(g) == r.k and g['count'].sum() == r.n, f'{len(g)} rows, {g["count"].sum()} captures')
# count totals
y = q('select sum(lower_count+upper_count) n from aux_yurubi').n[0]
ok('yurubi_total', o[o.source_id == 'B:yurubi']['count'].sum() == y, y)
t = q('select sum(ground) g, sum(canopy) c from v5_nigeria_source_counts')
tg = o[o.source_id == 'B:tanshi2021'].groupby('layer_native')['count'].sum()
ok('tanshi_ground_canopy', tg['ground'] == t.g[0] and tg['canopy'] == t.c[0], dict(tg))
pk = q('select * from exp_pakitza')
pg = o[o.source_id == 'B:pakitza'].groupby('taxon_original')['count'].sum()
cells = pk.set_index('taxon_original')[['h0_5', 'h6_10', 'h11_15', 'h16_20', 'h_gt20']].sum(axis=1)
ok('pakitza_bins_equal_source_cells', (pg.reindex(cells.index) == cells).all(), f'{int(cells.sum())} captures in bins; printed N {int(pk.N_printed.sum())}; {int((pk.review != "ok").sum())} rows flagged by source review')
iw = q('select * from exp_iwokrama')
ok('iwokrama_percent_pairs_sum_100', ((iw.lower_pct46 + iw.upper_pct46).dropna().between(99, 101)).all(), f'{iw.lower_pct46.notna().sum()} taxa with percents')
# Erasmy: integrated sums equal the CSV
er = pd.read_csv(f'{ext}/erasmy_species_act.csv.gz')
taxa = [x for x in er.columns if x not in ('plot', 'plot_def', 'date', 'habitat', 'structure', 'height', 'temp.mean')]
eg = o[o.source_id.str.contains('erasmy')]
ok('erasmy_total_equals_csv', np.isclose(eg['count'].sum(), er[taxa].values.sum()), f'{eg["count"].sum()} activity units over {len(er)} detector-nights, 8 plots')
# Erasmy E1 vs the cohort's Belarus native view (does the DB hold a subset of nights?)
e1 = eg[eg.source_id == 'A2:erasmy_E1'].groupby('layer_native')['count'].sum()
bn = o[o.source_id == 'A2:belarus_matched_nights'].groupby('layer_native')['count'].sum()
ok('erasmy_E1_contains_cohort_nights', (e1.reindex(bn.index) >= bn).all(), f'E1 all nights {dict(e1)} vs cohort matched nights {dict(bn)}')
# Nouragues passes
pf = pd.read_csv(f'{ext}/nouragues_sabah_pass_features.csv.gz', low_memory=False)
ng = o[o.source_id == 'A2:nouragues_passes_buzz']
ok('nouragues_passes_equal_csv', ng['count'].sum() == (pf.landscape == 'Nouragues').sum(), f'{int(ng["count"].sum())} passes; buzz {int(pf[pf.landscape=="Nouragues"].buzz.sum())}')
# duplicates within a source
dup = o.duplicated(['source_id', 'panel_id', 'station', 'period', 'layer_native', 'taxon_original']).sum()
ok('no_duplicate_cells_within_source', dup == 0, dup)
# every A2 source shares its stack group with an A source or is an alternative of one landscape in A
s = q('select * from int_source')
a_land = set(s[s.tier == 'A'].landscape_id)
ok('A2_and_A+_landscapes_are_in_cohort', set(s[s.tier.isin(['A2', 'A+'])].landscape_id) <= a_land, '')
newB = s[s.tier.isin(['B', 'C'])]
ok('B_C_landscapes_listed', True, ', '.join(sorted(set(newB.landscape_id.dropna()))))
ok('integrity', c.execute('pragma integrity_check').fetchone()[0] == 'ok', '')
r = pd.DataFrame(checks)
print(r.to_string())
r.to_csv(sys.argv[1].replace('.sqlite', '_verify.csv'), index=False)
sys.exit(0 if r.passed.all() else 1)
