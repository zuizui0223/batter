"""Integrated DB v9 = guild v8 canonical + consolidation. Append-only: no v8 row or table changes.

Usage: python extend_v9.py INTEGRATED_V8.sqlite OUTPUT_V9.sqlite

1. Fold the v5-v8 side tables that carry layer information into int_layer_obs (new tiers):
     Bb  interval counts (count_lo..count_hi) at species level: Mulanje fruit bats (Curran 2012), Duco 2023 (Luzon+Mindanao
         pooled), Simandou cell bounds (Fahr & Ebigbo; replaces the presence-only C rows in the v9 default frame)
     Bg  group-level counts, no species key: Mulanje fruit vs animal-eating bats by site, ground vs canopy, with net-hours
     B   Tanshi 2021 counts re-entered with the recovered layer effort (967.4 vs 1842.3 m2h; ground row sum 16 vs printed 15)
     C   Tanshi 2019 canopy-only counts at A2/B2 (no lower layer sampled)
     A2  Polillo panels P1-P3 with ground/subcanopy/tunnel effort (same campaign as the cohort Polillo rows)
   Mbam (method totals, net heights not separable), Dja (ground+canopy pooled) and Vietnam field modes are registered only.
2. Consolidation: int_catalog (every int_ table: role, status, superseded_by), int_representation_choice (one preferred
   source per stack group), views int_default_frame_v9, int_guild_current, int_guild_evidence_all, int_forest_intake_all,
   int_tierA_coverage_current, int_trait_wide_current.
3. int_species_current: concept_key -> current_key (5 genus-transfer duplicates merged; MDD check flag; v8 alerts carried).
"""
import sqlite3, sys, re, json, shutil
from pathlib import Path
import pandas as pd, numpy as np

src_db, out = Path(sys.argv[1]), Path(sys.argv[2])
assert not out.exists()
shutil.copy(src_db, out)
c = sqlite3.connect(out)
q = lambda s: pd.read_sql(s, c)
obs0 = q('select * from int_layer_obs'); src0 = q('select * from int_source'); tax0 = q('select * from int_taxon')
assert len(obs0) == 7478 and len(src0) == 146
COLS = list(obs0.columns); SCOLS = list(src0.columns); TCOLS = list(tax0.columns)
cl = q('select taxon_key, candidate_name from taxonomy_candidate_links'); cl = cl[cl.candidate_name.notna()]
one = cl.groupby('taxon_key').candidate_name.nunique()
CONCEPT = {k: v.lower() for k, v in zip(cl.taxon_key, cl.candidate_name) if one[k] == 1}
MDD = set(CONCEPT.values())
seen = {}
for r in tax0.dropna(subset=['taxon_key', 'concept_key']).itertuples():
    seen.setdefault(r.taxon_key, r.concept_key)
def nkey(x):
    s = re.sub(r'\b(cf|aff)\.\s*', '', str(x).strip())
    t = s.split()
    if len(t) >= 3 and t[1].endswith('.') and len(t[1]) <= 3:
        t = [t[0], t[2]]
    return f'{t[0].lower()}_{re.sub("[^a-z]", "", t[1].lower())}' if len(t) >= 2 else None
def concept_of(k):
    if not k: return None
    if k in seen: return seen[k]
    if k in CONCEPT: return CONCEPT[k]
    if k in MDD: return k
    g, e = k.split('_', 1); stem = re.sub(r'(us|a|um|i|ii|is|e)$', '', e)
    hits = sorted({x for x in MDD if x.startswith(g + '_') and re.sub(r'(us|a|um|i|ii|is|e)$', '', x.split('_', 1)[1]) == stem})
    return hits[0] if len(hits) == 1 else k

new, srcs = [], []
def source(**kw):
    d = {k: None for k in SCOLS}; d.update(kw); srcs.append(d)
def row(**kw):
    d = {k: None for k in COLS}; d.update(kw)
    if d.get('taxon_key') is None and not str(d['taxon_original']).startswith('group:'):
        d['taxon_key'] = nkey(d['taxon_original'])
    d['key_rule'] = d.get('key_rule') or ('group_label' if str(d['taxon_original']).startswith('group:') else 'binomial')
    d['concept_key'] = concept_of(d['taxon_key']); d['concept_rule'] = 'v9_registry_or_mdd' if d['concept_key'] else None
    if d.get('n_layers') and d['n_layers'] > 1 and d.get('layer_rank') is not None:
        d['layer_rel'] = d['layer_rank'] / (d['n_layers'] - 1)
    new.append(d)

# ---- Mulanje (Curran et al. 2012)
mg = q('select * from int_mulanje_group_counts_v6'); mb = q('select * from int_mulanje_fruit_bounds_v6')
MUL = 'Curran2012 doi:10.1017/S0266467412000193 Table 1, Table 2, S6'
source(source_id='Bg:mulanje_groups', landscape_id='Mulanje', campaign_id='Curran2012_Mulanje', method='capture', tier='Bg',
       representation='fruit vs animal-eating bats x ground/canopy nets per site, with net-hours', stack_group='Curran2012_Mulanje_groups',
       relation='new landscape (one mountain, 8 sites, 7 paired)', record_unit='capture_record (group totals)', effort_status='net-hours per layer per site',
       layers='ground|canopy', origin_table='int_mulanje_group_counts_v6', original_gate='coarse groups only; canopy on 28 of 51 nights',
       citation=MUL, prior_exposure='guild_v6 group contrast')
for r in mg.itertuples():
    for grp in ['fruit', 'animal']:
        for lay, rank, eff in [('ground', 0, r.ground_net_hours), ('canopy', 1, r.canopy_net_hours)]:
            v = getattr(r, f'{grp}_{lay}')
            if pd.isna(v) or pd.isna(eff):
                continue
            row(source_id='Bg:mulanje_groups', landscape_id='Mulanje', panel_id=f'site{r.site}', station=f'site{r.site}', method='capture',
                layer_native=lay, layer_rank=rank, n_layers=2, taxon_original=f'group:{grp}_bats', count=float(v), effort=float(eff),
                effort_unit='net_hours', extra=json.dumps({'elevation_m': r.elevation_m, 'harp_hours': r.harp_hours,
                'animal_harp': None if grp == 'fruit' else r.animal_harp}), origin_table='int_mulanje_group_counts_v6', origin_key=f'site {r.site}', tier='Bg')
source(source_id='Bb:mulanje_fruit', landscape_id='Mulanje', campaign_id='Curran2012_Mulanje', method='capture', tier='Bb',
       representation='fruit-bat species x site interval counts per layer (bounds from margins)', stack_group='Curran2012_Mulanje_fruit_species',
       relation='new landscape', record_unit='capture_record bounds', effort_status='net-hours per layer per site (from group table)',
       layers='ground|canopy', origin_table='int_mulanje_fruit_bounds_v6', original_gate='mathematical bounds, not joint cells; site 2 excluded by source discrepancy',
       citation=MUL, prior_exposure='guild_v6')
eff = mg.set_index('site')
for r in mb.itertuples():
    for lay, rank, lo, hi, e in [('ground', 0, r.lower_min, r.lower_max, eff.loc[r.site, 'ground_net_hours']), ('canopy', 1, r.upper_min, r.upper_max, eff.loc[r.site, 'canopy_net_hours'])]:
        row(source_id='Bb:mulanje_fruit', landscape_id='Mulanje', panel_id=f'site{r.site}', station=f'site{r.site}', method='capture', layer_native=lay,
            layer_rank=rank, n_layers=2, taxon_original=r.source_taxon, count=(lo + hi) / 2, count_lo=float(lo), count_hi=float(hi),
            effort=float(e), effort_unit='net_hours', extra=json.dumps({'species_total': int(r.total)}), origin_table='int_mulanje_fruit_bounds_v6',
            origin_key=f'site {r.site}|{r.source_taxon}', tier='Bb')
# ---- Duco et al. 2023
du = q('select * from int_duco_partial_bounds_v5')
source(source_id='Bb:duco2023', landscape_id='Duco_Luzon_Mindanao', campaign_id='Duco2023', method='capture', tier='Bb',
       representation='species x habitat upper-count bounds from table margins', stack_group='Duco2023', relation='new (pooled Luzon+Mindanao; not one landscape)',
       record_unit='capture_record bounds', effort_status='margins only', layers='lower|upper', origin_table='int_duco_partial_bounds_v5',
       original_gate='marginal constraints; not observed joint counts', citation='Duco et al. 2023 Tables 2, 4', prior_exposure='guild_v5')
for r in du.itertuples():
    for lay, rank, lo, hi in [('lower', 0, r.total - r.upper_count_max, r.total - r.upper_count_min), ('upper', 1, r.upper_count_min, r.upper_count_max)]:
        row(source_id='Bb:duco2023', landscape_id='Duco_Luzon_Mindanao', panel_id=r.habitat, method='capture', layer_native=lay, layer_rank=rank,
            n_layers=2, taxon_original=r.taxon_original, count=(lo + hi) / 2, count_lo=float(lo), count_hi=float(hi),
            extra=json.dumps({'total': int(r.total), 'upper_rate_fraction': [r.upper_rate_fraction_min, r.upper_rate_fraction_max], 'direction': r.direction}),
            origin_table='int_duco_partial_bounds_v5', origin_key=f'{r.habitat}|{r.taxon_original}', tier='Bb')
# ---- Simandou cell bounds
sb = q('select * from int_simandou_bounds_v6'); se = q('select * from int_simandou_effort_v6').set_index('cell').hours
source(source_id='Bb:simandou_bounds', landscape_id='Simandou', campaign_id='Fahr_Ebigbo2004', method='capture', tier='Bb',
       representation='species x method x elevation cell bounds (one count unallocated)', stack_group='Fahr_Ebigbo2004', relation='same campaign as C:simandou (upgrade)',
       record_unit='capture_record bounds', effort_status='hours per cell (Table 6.2)', layers='ground|canopy (+harp, method)',
       origin_table='int_simandou_bounds_v6', original_gate='conditional bounds; canopy sampled lowland only', citation='Fahr & Ebigbo 2004 RAP Bulletin 35 Tables 6.1-6.3',
       prior_exposure='guild_v6')
for r in sb.itertuples():
    meth, elev = r.cell.split('_')
    lay, rank = {'ground': ('ground', 0), 'canopy': ('canopy', 1), 'harp': ('harp', None)}[meth]
    row(source_id='Bb:simandou_bounds', landscape_id='Simandou', panel_id=f'{elev}land', method='harp' if meth == 'harp' else 'capture', layer_native=lay,
        layer_rank=rank, n_layers=2 if rank is not None else None, taxon_original=r.source_taxon, count=(r.min_count + r.max_count) / 2,
        count_lo=float(r.min_count), count_hi=float(r.max_count), effort=float(se.get(r.cell, np.nan)), effort_unit='hours',
        origin_table='int_simandou_bounds_v6', origin_key=f'{r.source_taxon}|{r.cell}', tier='Bb')
# ---- Tanshi 2021 with recovered effort
ne = q('select * from int_nigeria_effort_recovery_v5').set_index('method')
t21 = obs0[obs0.source_id == 'B:tanshi2021']
source(source_id='B:tanshi2021_effort', landscape_id='Afi_CrossRiver', campaign_id='Tanshi2021', method='capture', tier='B',
       representation='ground/canopy counts with recovered layer effort', stack_group='Tanshi2021', relation='same counts as B:tanshi2021, effort added',
       record_unit='capture_record', effort_status='known: ground 967.4, canopy 1842.3 m2h (Afi+Cross River pooled)', layers='ground|canopy',
       origin_table='int_layer_obs(B:tanshi2021) + int_nigeria_effort_recovery_v5', original_gate='ground row sum 16 vs printed 15 (quarantined discrepancy)',
       citation='https://doi.org/10.3161/15081109ACC2021.23.2.004', prior_exposure='guild_v5')
for r in t21.itertuples():
    row(source_id='B:tanshi2021_effort', landscape_id='Afi_CrossRiver', panel_id=r.panel_id, method='capture', layer_native=r.layer_native,
        layer_rank=r.layer_rank, n_layers=2, taxon_original=r.taxon_original, taxon_key=r.taxon_key, count=r.count,
        effort=float(ne.loc[r.layer_native, 'effort']), effort_unit='m2h', extra=r.extra, origin_table='int_layer_obs', origin_key=f'obs_id {r.obs_id}', tier='B')
# ---- Tanshi 2019 canopy-only
n19 = q('select * from int_nigeria_canopy_only_v7')
source(source_id='C:tanshi2019_canopy_only', landscape_id='Nigeria_south_2019', campaign_id='Tanshi2019', method='capture', tier='C',
       representation='canopy-only site counts (A2, B2)', stack_group='Tanshi2019', relation='new site set; lower layer not sampled', record_unit='capture_record',
       effort_status='canopy net-nights only', layers='canopy', origin_table='int_nigeria_canopy_only_v7', original_gate='no lower effort',
       citation='Tanshi 2019 (corrected site table)', prior_exposure='guild_v7')
for r in n19.itertuples():
    row(source_id='C:tanshi2019_canopy_only', landscape_id='Nigeria_south_2019', panel_id=r.site, station=r.site, method='capture', layer_native='canopy',
        layer_rank=1, n_layers=2, taxon_original=r.source_taxon, count=float(r.canopy_count), presence=1, effort=float(r.canopy_net_nights),
        effort_unit='net_nights', origin_table='int_nigeria_canopy_only_v7', origin_key=f'{r.site}|{r.source_taxon}', tier='C')
# ---- Polillo panels with effort (A2 of the cohort campaign)
pp = q('select * from int_polillo_effort_comparison_v7')
source(source_id='A2:polillo_panels_effort', landscape_id='Polillo_Sibulan', campaign_id='Alviola1999_Sibulan', method='capture', tier='A2',
       representation='P1 agroforest, P2 secondary, P3 primary: ground/subcanopy nets + tunnel, effort per panel', stack_group='Alviola1999_Sibulan',
       relation='same campaign as cohort; P1 is not forest', record_unit='capture_record', effort_status='net-nights per layer per panel', layers='ground|subcanopy (+tunnel)',
       origin_table='int_polillo_effort_comparison_v7', original_gate='descriptive; tunnel separate method', citation='Polillo report Table 6', prior_exposure='guild_v7')
for r in pp.itertuples():
    for lay, rank, v, e in [('ground', 0, r.ground, r.ground_effort), ('subcanopy', 1, r.subcanopy, r.subcanopy_effort), ('tunnel', None, r.tunnel, r.tunnel_effort)]:
        row(source_id='A2:polillo_panels_effort', landscape_id='Polillo_Sibulan', panel_id=f'{r.panel} {r.habitat}', method='tunnel_net' if lay == 'tunnel' else 'capture',
            layer_native=lay, layer_rank=rank, n_layers=2 if rank is not None else None, taxon_original=r.source_taxon, count=float(v), effort=float(e),
            effort_unit='net_nights', origin_table='int_polillo_effort_comparison_v7', origin_key=f'{r.panel}|{r.source_taxon}', tier='A2')
# ---- registered only
for sid, camp, rep, why, tab, cite in [
    ('M:mbam2024', 'Grunwald2024_Mbam', '15 taxa, 47 captures by method (ordinary vs triple-high array)', 'lower net of the array is not canopy height; effort inconsistent', 'int_mbam_method_counts_v7', '10.3161/15081109ACC2024.26.2.011'),
    ('X:dja_phase1', 'Dja_phase1', '24 taxa x 4 habitats, 322 captures', 'ground and canopy nets pooled: horizontal only', 'int_dja_habitat_counts_v8', 'Rufford report 25283-1 Table 1'),
    ('X:vietnam_field_modes', 'Abramov_Dalat', '4 behavioural examples with heights', 'not capture counts', 'int_field_modes_v8', 'kmkjournals RJT 8(2):61-73')]:
    source(source_id=sid, campaign_id=camp, tier=sid[0], representation=rep, stack_group=camp, relation=why, origin_table=tab, original_gate=why, citation=cite, method='capture')

# Old frame views filter by tier only, so appended B/C rows would leak into them (Tanshi 2021 would be counted twice).
# Freeze them at their v8 content (obs_id <= 7478); verify_v9 checks that their rows equal v8's.
c.execute('drop view int_default_frame_v3'); c.execute('drop view int_default_frame_v4'); c.execute('drop view int_default_frame')
c.execute("create view int_default_frame as select * from int_layer_obs where tier in ('A','A+','B','C','I') and obs_id <= 7478")
c.execute("create view int_default_frame_v3 as select o.*,g.guild as guild_v3,g.status as guild_status_v3 from int_default_frame o left join int_guild_concept g using(concept_key)")
c.execute("create view int_default_frame_v4 as select o.*, g.guild as guild_v3, g.status as guild_status_v3 from int_layer_obs o left join int_guild_concept g using(concept_key) where o.tier in ('A','A+','B','C','I') and o.obs_id <= 7478")
O = pd.DataFrame(new)[COLS]
O['obs_id'] = range(int(obs0.obs_id.max()) + 1, int(obs0.obs_id.max()) + 1 + len(O))
O.to_sql('int_layer_obs', c, if_exists='append', index=False)
L = pd.DataFrame([('Mulanje', 'Malawi', 'Africa', -15.95, 35.63, 'mean of 8 site coordinates (Curran 2012)'),
                  ('Duco_Luzon_Mindanao', 'Philippines', 'Asia', None, None, 'pooled Luzon + Mindanao (not one landscape)'),
                  ('Nigeria_south_2019', 'Nigeria', 'Africa', None, None, 'Tanshi 2019 canopy-only sites A2, B2')],
                 columns=['landscape_id', 'country', 'region', 'lat', 'lon', 'coordinate_note'])
L.to_sql('int_landscape', c, if_exists='append', index=False)
S = pd.DataFrame(srcs)
agg = O.groupby('source_id').agg(obs_rows=('obs_id', 'size'), taxa=('concept_key', 'nunique')).reset_index()
S = S.drop(columns=['obs_rows', 'taxa', 'country', 'region']).merge(agg, how='left').merge(
    pd.concat([q('select landscape_id, country, region from int_landscape')]).drop_duplicates('landscape_id'), how='left')
S[SCOLS].to_sql('int_source', c, if_exists='append', index=False)
t2 = (O.groupby(['taxon_original', 'taxon_key', 'key_rule', 'concept_key', 'concept_rule'], dropna=False)
        .agg(rows=('obs_id', 'size'), sources=('source_id', lambda x: ';'.join(sorted(set(x))))).reset_index())
t2['in_frozen_208'] = t2.taxon_key.isin(set(q('select taxon_key from species_feature_coverage').taxon_key)); t2['note'] = None
t2[TCOLS].to_sql('int_taxon', c, if_exists='append', index=False)

# ---- representation choice: one preferred source per stack group (for the default frame)
allsrc = q('select * from int_source')
TIER_RANK = {'A': 0, 'A+': 1, 'B': 2, 'Bb': 3, 'C': 4, 'I': 5}
PREFER = {'Tanshi2021': 'B:tanshi2021_effort', 'Fahr_Ebigbo2004': 'Bb:simandou_bounds'}
ch = []
for sg, g in allsrc[allsrc.tier.isin(list(TIER_RANK))].groupby('stack_group'):
    if sg in PREFER:
        keep = [PREFER[sg]]; rule = 'better representation of the same campaign (effort or bounds)'
    else:
        keep = list(g.source_id); rule = 'single representation' if len(g) == 1 else 'distinct panels of one stack group'
    for s_ in g.source_id:
        ch.append(dict(stack_group=sg, source_id=s_, tier=g.set_index('source_id').tier[s_], in_default_v9=s_ in keep, rule=rule))
CH = pd.DataFrame(ch); CH.to_sql('int_representation_choice', c, index=False)
c.execute("""create view int_default_frame_v9 as select o.* from int_layer_obs o join int_representation_choice r using(source_id)
             where r.in_default_v9 = 1 and (o.layer_rank is not null or o.tier = 'I')""")

# ---- current species key
cur = q("select distinct concept_key from int_layer_obs where concept_key is not null")
MERGE = {'pipistrellus_subflavus': 'perimyotis_subflavus', 'phyllostomus_stenops': 'phylloderma_stenops',
         'vampyressa_macconnelli': 'mesophylla_macconnelli', 'vampyressa_brocki': 'vampyriscus_brocki', 'tonatia_brasiliense': 'lophostoma_brasiliense'}
al = q('select concept_key, issue, action from int_taxonomy_alerts_v8').set_index('concept_key')
cur['current_key'] = cur.concept_key.map(lambda k: MERGE.get(k, k))
cur['rule'] = np.where(cur.concept_key.isin(MERGE), 'genus transfer duplicate merged', 'unchanged')
cur['mdd_checked'] = cur.concept_key.isin(MDD) | cur.current_key.isin(MDD)
cur['alert'] = cur.concept_key.map(al.issue); cur['alert_action'] = cur.concept_key.map(al.action)
cur.to_sql('int_species_current', c, index=False)

# ---- current views and union views
c.execute('create view int_guild_current as select * from int_guild_concept_v8')
c.execute('create view int_tierA_coverage_current as select * from int_tierA_coverage_v8')
c.execute('create view int_trait_wide_current as select * from int_trait_wide_v4')
ev = []
for v in [5, 6, 7, 8]:
    ev.append(f"select {v} as guild_version, * from int_guild_evidence_v{v}")
c.execute('create view int_guild_evidence_all as ' + ' union all '.join(ev))
intake = []
for v, sel in [(4, "candidate_id as candidate, region, country || ' ' || site as site, source, status, coalesce(blocker, evidence) as detail"),
               (5, "candidate, region, null as site, source, decision as status, detail"),
               (6, "candidate, region, null as site, source, decision as status, note as detail"),
               (7, "campaign as candidate, region, null as site, source, status, next_gate as detail"),
               (8, "campaign as candidate, region, null as site, source, status, next_gate as detail")]:
    intake.append(f"select 'guild_v{v}' as round, {sel} from int_forest_intake_v{v}")
intake.append("select 'v2_register' as round, campaign_id as candidate, region, landscape_id as site, citation as source, original_gate as status, representation as detail from int_source where tier = 'M'")
c.execute('create view int_forest_intake_all as ' + ' union all '.join(intake))

# ---- catalog of int_ tables
names = [r[0] for r in c.execute("select name from sqlite_master where type in ('table','view') and name like 'int_%' order by name")]
def role(n):
    if n in ('int_layer_obs', 'int_source', 'int_taxon', 'int_landscape', 'int_trait', 'int_species_attribute', 'int_flight_positions',
             'int_repo_scan', 'int_representation_choice', 'int_species_current'): return 'core', 'current', None
    if n.startswith('int_default_frame'): return 'analysis frame', 'current' if n == 'int_default_frame_v9' else 'superseded (frozen at v8 content)', None if n == 'int_default_frame_v9' else 'int_default_frame_v9'
    if n.endswith('_current') or n.endswith('_all'): return 'current view', 'current', None
    m = re.match(r'int_guild_concept(_v(\d+))?$', n)
    if m: return 'guild', 'superseded', 'int_guild_current'
    if n.startswith('int_tierA'): return 'coverage', 'superseded', 'int_tierA_coverage_current'
    if n.startswith('int_trait_wide'): return 'traits', 'superseded' if n != 'int_trait_wide_v4' else 'current (via int_trait_wide_current)', 'int_trait_wide_current' if n != 'int_trait_wide_v4' else None
    if n.startswith('int_forest_intake') or n.startswith('int_guild_evidence'): return 'ledger', 'folded into union view', 'int_forest_intake_all' if 'intake' in n else 'int_guild_evidence_all'
    if n in ('int_mulanje_group_counts_v6', 'int_mulanje_fruit_bounds_v6', 'int_duco_partial_bounds_v5', 'int_simandou_bounds_v6',
             'int_nigeria_canopy_only_v7', 'int_polillo_effort_comparison_v7'):
        return 'source side table', 'folded into int_layer_obs (v9)', 'int_layer_obs'
    if any(x in n for x in ['simandou_effort', 'nigeria_effort', 'mulanje_fruit_margins', 'mulanje_group_contrast', 'polillo_panel', 'simandou_presence']):
        return 'source side table', 'used by v9 rows or derived; kept', None
    if any(x in n for x in ['mbam', 'dja', 'field_modes']): return 'auxiliary source', 'registered (not layer rows)', 'int_source'
    return 'auxiliary', 'current', None
cat = []
for n in names:
    typ = c.execute('select type from sqlite_master where name=?', (n,)).fetchone()[0]
    rows = c.execute(f'select count(*) from "{n}"').fetchone()[0]
    r_, st, sup = role(n)
    cat.append(dict(name=n, type=typ, rows=rows, role=r_, status=st, superseded_by=sup))
pd.DataFrame(cat).to_sql('int_catalog', c, index=False)
assert c.execute('pragma integrity_check').fetchone()[0] == 'ok'
c.commit()

d9 = q('select * from int_default_frame_v9')
sp = q('select * from int_species_current').set_index('concept_key').current_key
res = dict(new_obs=len(O), new_sources=len(S), default_v9_landscapes=d9.landscape_id.nunique(), default_v9_concepts=d9.concept_key.nunique(),
           default_v9_current_species=d9.concept_key.dropna().map(sp).nunique(), default_v9_sources=d9.source_id.nunique(), default_v9_rows=len(d9),
           default_v9_tierA_landscapes=d9[d9.tier == 'A'].landscape_id.nunique(), merged_concepts=int((q('select * from int_species_current').rule != 'unchanged').sum()),
           catalog=pd.DataFrame(cat).status.value_counts().to_dict())
print(json.dumps(res, indent=1, default=str))
json.dump(res, open(str(out).replace('.sqlite', '_result.json'), 'w'), indent=1, default=str)
