"""Build the integrated bat vertical-layer database (int_* tables) on top of the replayed v7 SQLite.

Usage: python build_integrated.py V7.sqlite EXT_DIR OUTPUT.sqlite

Nothing in the v7 tables is changed. New tables:
  int_source     one row per source unit (campaign x representation), with tier, relation to the
                 paired cohort, stack group (never sum two representations of one stack group)
  int_layer_obs  one long table of species x layer observations from every source
  int_taxon      literal label -> unified key, match rule
  int_landscape  landscape -> country, region, coordinates
Tiers:
  A    paired counts with known or nominal-equal layer effort (formal two-layer cohort)
  A2   same campaign as an A unit, other representation (more layers, plot or night level)
  A+   new panels of an A landscape (same region, new plots), paired effort
  B    counts, proportions or rates by layer, effort unknown or unmatched
  C    presence/incidence or modal stratum only
  M    layer margins only (no species x layer cells); registered, no rows
  G    GPS height tracks; registered, not loaded
  X    non-vertical (registered for completeness)
"""
import sqlite3, sys, re, gzip, json, hashlib, shutil
from pathlib import Path
import pandas as pd, numpy as np

v7, ext, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
assert not out.exists(), 'refuse to overwrite'
shutil.copy(v7, out)
c = sqlite3.connect(out)
q = lambda s: pd.read_sql(s, c)
assert q('select count(*) n from v6_retrospective_binary').n[0] == 1554

# ---------------------------------------------------------------- landscapes
L = [  # landscape, country, region, lat, lon (None = use DB coordinate)
 ('Aargau','Switzerland','Europe'),('Amana','Brazil','South America'),('Apennines','Italy','Europe'),
 ('BDFFP','Brazil','South America'),('Bavarian','Germany','Europe'),('Belarus_E1','Belarus','Europe'),
 ('Greensboro','USA','North America'),('Nouragues','French Guiana','South America'),('Thayatal','Austria','Europe'),
 ('Caparu','Colombia','South America'),('Carlos_Botelho','Brazil','South America'),('Catuaba','Brazil','South America'),
 ('Dzibilchaltun','Mexico','Mesoamerica'),('Guacharacal','Colombia','South America'),('Guaribas_SEMA3','Brazil','South America'),
 ('Madre_Selva','Peru','South America'),('Makiling','Philippines','Asia'),('Mocoa','Colombia','South America'),
 ('MorroSaoPedro','Brazil','South America'),('Morro_do_Elefante','Brazil','South America'),('Palanan','Philippines','Asia'),
 ('Paracou','French Guiana','South America'),('Paranapiacaba','Brazil','South America'),('PedrasGrandes','Brazil','South America'),
 ('Pinkaiti','Brazil','South America'),('Polillo_Sibulan','Philippines','Asia'),('RioDoce','Brazil','South America'),
 ('Rio_Itaya','Peru','South America'),('SaltoMorato','Brazil','South America'),('Tai','Ivory Coast','Africa'),
 ('Tolima','Colombia','South America'),
 ('Iwokrama','Guyana','South America'),('Pakitza','Peru','South America'),('San_Rafael','Peru','South America'),
 ('Yurubi','Venezuela','South America'),('Kuala_Lompat','Malaysia','Asia'),('Sepilok','Malaysia','Asia'),
 ('Hulu_Terengganu','Malaysia','Asia'),('Setiu_Wetland','Malaysia','Asia'),
 ('Redwood_CA','USA','North America'),('SC_pine','USA','North America'),('Millaa_Millaa','Australia','Oceania'),
 ('Afi_CrossRiver','Nigeria','Africa'),('Meru','Kenya','Africa'),('Simandou','Guinea','Africa'),
]
land = pd.DataFrame(L, columns=['landscape_id','country','region'])
coords = q('select landscape_id, avg(lat) lat, avg(lon) lon from forest_coordinate_candidates group by 1')
coords = pd.concat([coords, q('select landscape_id,lat,lon from exp_locations_supplement'),
                    q('select landscape_id,lat,lon from v4_tai_site')])
land = land.merge(coords.groupby('landscape_id').mean().reset_index(), how='left')
land['coordinate_note'] = np.where(land.lat.isna(), 'not in DB; see source', 'DB reference coordinate (not net plots)')

# ---------------------------------------------------------------- taxon normalisation
KNOWN = set(q('select taxon_key from species_feature_coverage').taxon_key) | set(
    q('select distinct taxon_key from v6_retrospective_binary').taxon_key.dropna())
LABEL_AUDIT = q('select taxon_original, taxon_key from taxonomy_original_label_audit')
LABEL2KEY = {re.sub(r'[^a-z]', '', str(a).lower()): b for a, b in zip(LABEL_AUDIT.taxon_original, LABEL_AUDIT.taxon_key) if isinstance(b, str)}
EU = {'Bbar':'barbastella_barbastellus','Enil':'eptesicus_nilssonii','Eser':'eptesicus_serotinus','Malc':'myotis_alcathoe',
      'Mdas':'myotis_dasycneme','Mdau':'myotis_daubentonii','Mnat':'myotis_nattereri','Nlei':'nyctalus_leisleri',
      'Nnoc':'nyctalus_noctula','Pnat':'pipistrellus_nathusii','Ppip':'pipistrellus_pipistrellus',
      'Ppyg':'pipistrellus_pygmaeus','Vmur':'vespertilio_murinus'}
EU_GROUPS = {'Myotis', 'Nyctaloid', 'Mbart', 'Phoch', 'Plecotus'}
TYPO = {'vampyresa_thyone':'vampyressa_thyone','vampyricus_bidens':'vampyriscus_bidens','vampyricus_brocki':'vampyriscus_brocki',
        'lampronycteris_brachiotis':'lampronycteris_brachyotis','vampyressa_pusila':'vampyressa_pusilla',
        'cynopterus_horsfieldi':'cynopterus_horsfieldii','dermanura_gnoma':'dermanura_gnomus'}
TRINOMIAL = {'miniopterus schreibersii villiersi':'miniopterus_villiersi'}
# concept key = MDD accepted name where the DB found exactly one candidate (taxonomy_candidate_links)
cl = q('select taxon_key, candidate_name from taxonomy_candidate_links')
cl = cl[cl.candidate_name.notna()]
one = cl.groupby('taxon_key').candidate_name.nunique()
CONCEPT = {k: v.lower() for k, v in zip(cl.taxon_key, cl.candidate_name) if one[k] == 1}
MDD = set(CONCEPT.values())
SYN = {  # literal keys outside the DB -> MDD accepted concept (genus moves / gender)
 'gardnerycteris_crenulatum':'gardnerycteris_crenulata','tonatia_silvicola':'lophostoma_silvicola',
 'lophostoma_silvicolum':'lophostoma_silvicola','glyphonycteris_sylvestris':'glyphonycteris_sylvestris',
 'micronycteris_sylvestris':'glyphonycteris_sylvestris','micronycteris_brachyotis':'lampronycteris_brachyotis',
 'artibeus_cinereus':'dermanura_cinerea','artibeus_gnomus':'dermanura_gnomus','artibeus_glaucus':'dermanura_glauca',
 'artibeus_anderseni':'dermanura_anderseni','lonchophylla_thomasi':'hsunycteris_thomasi','vampyressa_bidens':'vampyriscus_bidens',
 'tonatia_bidens':'tonatia_bidens'}
NOTE = {'sturnira_adrianae':'split from S. ludovici (Venezuela/Colombia); cohort key sturnira_ludovici may include it',
        'pteronotus_rubiginosus':'split from P. parnellii; cohort key pteronotus_parnellii (Amazonia) may be this concept',
        'balionycteris_maculata':'peninsular Malaysia populations now B. seimundi (MDD)'}
GENUS_ABBR = {}
def norm(label, source=None):
    s = str(label).strip()
    if s in ('', 'nan', 'None'):
        return None, 'empty'
    if '/' in s or '+' in s:
        return None, 'group_label'
    low = s.lower().replace('_', ' ')
    if low in TRINOMIAL:
        return TRINOMIAL[low], 'binomial'
    low = re.sub(r'\(.*?\)', ' ', low)
    low = re.sub(r'\b(cf|aff|nr)\.?\s', ' ', low)
    toks = [t for t in re.split(r'\s+', low) if t]
    if not toks:
        return None, 'empty'
    if len(toks) >= 3 and toks[1].endswith('.') and len(toks[1]) <= 3:
        toks = [toks[0], toks[2]]
    g = toks[0]
    if g.endswith('.') and len(g) <= 3:
        g = GENUS_ABBR.get((source, g[0]))
        if g is None:
            return None, 'abbreviated_genus_unresolved'
    else:
        GENUS_ABBR[(source, g[0])] = g
    if len(toks) < 2 or toks[1] in ('sp', 'sp.', 'spp', 'spp.', 'sp1', 'sp2') or toks[1].startswith('sp.'):
        return g, 'genus_only'
    return f"{g}_{re.sub('[^a-z]', '', toks[1])}", 'binomial'

def concept_of(k):
    if k in CONCEPT:
        return CONCEPT[k], 'mdd_single_candidate'
    if k in MDD:
        return k, 'mdd_accepted'
    if k in SYN:
        return SYN[k], 'manual_synonym'
    g, e = k.split('_', 1)
    stem = re.sub(r'(us|a|um|i|ii|is|e)$', '', e)
    hits = sorted({x for x in MDD if x.startswith(g + '_') and re.sub(r'(us|a|um|i|ii|is|e)$', '', x.split('_', 1)[1]) == stem})
    if len(hits) == 1:
        return hits[0], 'mdd_ending_variant'
    return k, 'literal_not_mdd_checked'

def resolve(label, source=None, given=None):
    """-> (literal_key, key_rule, concept_key, concept_rule)"""
    lab = str(label)
    if given is not None and str(given) not in ('', 'nan', 'None'):
        k, rule = str(given), 'source_key'
    elif lab in EU:
        k, rule = EU[lab], 'code_map'
    elif lab in EU_GROUPS:
        return None, 'group_label', None, None
    elif re.sub(r'[^a-z]', '', lab.lower()) in LABEL2KEY and LABEL2KEY[re.sub(r'[^a-z]', '', lab.lower())]:
        k, rule = LABEL2KEY[re.sub(r'[^a-z]', '', lab.lower())], 'label_audit'
    else:
        k, rule = norm(label, source)
        if k is None or rule == 'genus_only':
            return k, rule, None, None
    if k in TYPO:
        k, rule = TYPO[k], rule + '+typo_fix'
    ck, crule = concept_of(k)
    return k, rule, ck, crule

# ---------------------------------------------------------------- collectors
SRC, OBS = [], []
def source(**kw):
    SRC.append(kw)
def add(rows):
    OBS.extend(rows)

def layer_frame(df, src, landscape, layers, method, tier, count_col=None, **const):
    pass

# ------------------- Tier A: the paired two-layer cohort (v6 working view)
b = q('select * from v6_retrospective_binary')
for (camp, lid, meth), g in b.groupby(['campaign_id','landscape_id','method']):
    sid = f'A:{camp}'
    gate = ';'.join(sorted(set(g.analysis_gate.astype(str))))
    source(source_id=sid, landscape_id=lid, campaign_id=camp, method=meth, tier='A', representation='two_layer_binary',
           stack_group=camp, relation='paired_cohort_v6', record_unit=';'.join(sorted(set(g.count_unit.astype(str)))),
           effort_status='ratio_known_or_nominal_equal', layers='lower|upper', origin_table='v6_retrospective_binary',
           original_gate=gate, citation=';'.join(sorted(set(g.source_url.dropna().astype(str))))[:400],
           prior_exposure='development (all 31 landscapes analysed repeatedly)')
    for r in g.itertuples():
        ratio = r.effort_upper_lower_ratio
        add([dict(source_id=sid, landscape_id=lid, panel_id=r.condition, station=None, period=None, method=meth,
                  layer_native=r.layer, layer_rank=0 if r.layer == 'lower' else 1, n_layers=2,
                  height_lo_m=r.height_min_m, height_hi_m=r.height_max_m, taxon_original=r.taxon_original,
                  given_key=r.taxon_key, count=r.count, count_lo=None, count_hi=None, proportion=None, rate=None,
                  presence=None, effort=(1.0 if r.layer == 'lower' else ratio), effort_unit='relative_to_lower',
                  effort_abs=r.effort_m2h, effort_abs_unit='m2h' if pd.notna(r.effort_m2h) else None,
                  extra=None, origin_table='v6_retrospective_binary', origin_key=r.pair_id)])

# ------------------- Tier A2: alternative representations already in the DB
nat = q('select * from native_observations')
reg = q('select * from representation_registry').set_index('view_id')
ORDER = {'amana_capture_annex': ['low','high'], 'profiles_Amana': ['ground','subcanopy','canopy'],
         'profiles_Bavarian': ['ground','subcanopy','canopy'], 'belarus_matched_nights': ['low','mid','high'],
         'nouragues_hourly': ['low','high'], 'bdffp_2020_cf': ['u','um','lm','sc'], 'bdffp_2020_f': ['u','um','lm','sc'],
         'san_rafael_4': ['A','B','C','D']}
for vid, g in nat.groupby('view_id'):
    rr = reg.loc[vid]
    lid = g.landscape_id.iloc[0]
    tier = 'B' if vid == 'san_rafael_4' else 'A2'
    sid = f'{tier}:{vid}'
    order = ORDER[vid]
    source(source_id=sid, landscape_id=lid, campaign_id=rr.campaign_id, method=g.record_unit.iloc[0].split('_')[0],
           tier=tier, representation=vid, stack_group=rr.campaign_id, relation=rr.relationship_to_binary,
           record_unit=rr.record_unit, effort_status='unknown' if vid == 'san_rafael_4' else 'native_view',
           layers='|'.join(order), origin_table='native_observations', original_gate=rr.analysis_gate,
           citation=rr.source, prior_exposure='development view' if tier == 'A2' else 'U4A external diagnostic 2026-12-05')
    for r in g.itertuples():
        add([dict(source_id=sid, landscape_id=lid, panel_id=r.panel_id, station=r.station,
                  period=' '.join(x for x in [str(r.date) if pd.notna(r.date) else '', ('h' + str(r.hour)) if pd.notna(r.hour) else ''] if x) or None, method=None,
                  layer_native=r.layer, layer_rank=order.index(r.layer), n_layers=len(order), height_lo_m=None,
                  height_hi_m=None, taxon_original=r.taxon_original, given_key=r.taxon_key, count=r.count,
                  count_lo=None, count_hi=None, proportion=None, rate=None, presence=None, effort=r.effort,
                  effort_unit=r.effort_unit, effort_abs=None, effort_abs_unit=None, extra=r.count_status,
                  origin_table='native_observations', origin_key=f'{vid}')])

# Salto Morato 3 layers (exp_capture_native_additions)
g = q('select * from exp_capture_native_additions')
order = ['low','middle','high']
source(source_id='A2:salto_three_layers', landscape_id='SaltoMorato', campaign_id='capture_SaltoMorato', method='capture',
       tier='A2', representation='three_layer', stack_group='capture_SaltoMorato', relation='overlaps_binary_capture',
       record_unit='capture_record', effort_status='equal_m2h_per_layer', layers='low|middle|high',
       origin_table='exp_capture_native_additions', original_gate='same campaign; no additive binary',
       citation=';'.join(sorted(set(g.source_url.astype(str))))[:300], prior_exposure='development view')
for r in g.itertuples():
    add([dict(source_id='A2:salto_three_layers', landscape_id='SaltoMorato', panel_id='pooled', station=None, period=r.period,
              method='capture', layer_native=r.layer_original, layer_rank=order.index(r.layer_original), n_layers=3,
              height_lo_m=None, height_hi_m=None, taxon_original=r.species, given_key=None, count=r.count, count_lo=None,
              count_hi=None, proportion=None, rate=None, presence=None, effort=r.effort_m2h_per_layer, effort_unit='m2h',
              effort_abs=r.effort_m2h_per_layer, effort_abs_unit='m2h', extra=None,
              origin_table='exp_capture_native_additions', origin_key=r.locator)])

# Apennines plot-level (Cistrone)
g = q('select * from exp_cistrone_bat_native')
order = sorted(g.layer.unique(), key=lambda x: {'ground': 0, 'canopy': 1}.get(x, 0.5))
source(source_id='A2:cistrone_plots', landscape_id='Apennines', campaign_id='acoustic_Apennines', method='acoustic',
       tier='A2', representation='plot_level', stack_group='acoustic_Apennines', relation='overlaps_binary_acoustic',
       record_unit=';'.join(sorted(set(g.unit.astype(str)))), effort_status='nominal_nights_per_plot', layers='|'.join(order),
       origin_table='exp_cistrone_bat_native', original_gate='same campaign; no additive binary',
       citation=g.source_url.iloc[0], prior_exposure='development view (Cistrone plot contrasts)')
for r in g.itertuples():
    add([dict(source_id='A2:cistrone_plots', landscape_id='Apennines', panel_id=r.forest, station=r.plot, period=None,
              method='acoustic', layer_native=r.layer, layer_rank=order.index(r.layer), n_layers=len(order),
              height_lo_m=r.detector_height_m, height_hi_m=r.detector_height_m, taxon_original=r.taxon_original,
              given_key=None, count=r.count, count_lo=None, count_hi=None, proportion=None, rate=None, presence=None,
              effort=r.actual_effort if pd.notna(r.actual_effort) else r.nominal_nights, effort_unit='nights',
              effort_abs=None, effort_abs_unit=None, extra=r.taxonomy, origin_table='exp_cistrone_bat_native',
              origin_key=r.source_sha256)])

# Integrated-3D-SDM ledger multi-layer rows not already present (southern 3 layers, acoustic multiheight)
i3 = pd.read_csv(ext / 'i3d_observation_rows.csv')
keep = (i3.representation == 'southern_three_layers') | ((i3.representation == 'acoustic_multiheight') &
        i3.landscape.isin(['Aargau', 'BDFFP', 'Thayatal']))
for (rep, lid), g in i3[keep].groupby(['representation', 'landscape']):
    sid = f'A2:{rep}:{lid}'
    strata = sorted(g.stratum.astype(str).unique(), key=lambda x: {'lower': 0, 'middle': 1, 'upper': 2}.get(x, x))
    source(source_id=sid, landscape_id=lid, campaign_id=g.campaign_id.iloc[0], method=g.method.iloc[0], tier='A2',
           representation=rep, stack_group=g.campaign_id.iloc[0].replace(f'{lid}_acoustic', f'acoustic_{lid}'),
           relation='same campaign, more layers', record_unit=g.effort_unit.iloc[0], effort_status='as ledger',
           layers='|'.join(strata), origin_table='repo:integrated_3d_sdm/observation_rows.csv@7d72227',
           original_gate=';'.join(sorted(set(g.status.astype(str)))), citation=';'.join(sorted(set(g.citation.astype(str))))[:300],
           prior_exposure='development view')
    for r in g.itertuples():
        add([dict(source_id=sid, landscape_id=lid, panel_id=r.condition, station=None, period=None, method=r.method,
                  layer_native=str(r.stratum), layer_rank=strata.index(str(r.stratum)), n_layers=len(strata),
                  height_lo_m=r.height_lo_m, height_hi_m=r.height_hi_m, taxon_original=r.source_species, given_key=r.species_key,
                  count=r.count, count_lo=None, count_hi=None, proportion=None, rate=None, presence=None, effort=r.effort,
                  effort_unit=r.effort_unit, effort_abs=r.reported_absolute_effort, effort_abs_unit=r.absolute_effort_unit,
                  extra=r.detector_positions_m if pd.notna(r.detector_positions_m) else None,
                  origin_table='repo:integrated_3d_sdm/observation_rows.csv', origin_key=f'line {r.source_line}')])

# Nouragues pass level with feeding buzzes (Gomes et al.), aggregated to site x layer x species
pf = pd.read_csv(ext / 'nouragues_sabah_pass_features.csv.gz', low_memory=False)
nh = q("select distinct taxon_key from native_observations where view_id='nouragues_hourly'").taxon_key.dropna()
code = {}
for k in nh:
    gname, e = k.split('_')
    code[gname[:3] + e[:3]] = k
pn = pf[pf.landscape == 'Nouragues']
agg = pn.groupby(['site', 'layer', 'species']).agg(passes=('file', 'size'), buzz=('buzz', 'sum')).reset_index()
nights = pn.groupby(['site', 'layer']).night.nunique().rename('nights').reset_index()
agg = agg.merge(nights)
source(source_id='A2:nouragues_passes_buzz', landscape_id='Nouragues', campaign_id='acoustic_Nouragues', method='acoustic',
       tier='A2', representation='pass_level_with_feeding_buzz', stack_group='acoustic_Nouragues',
       relation='overlaps_binary_acoustic', record_unit='acoustic_pass; buzz passes in extra', effort_status='nights per tower layer',
       layers='below|above', origin_table='repo:acoustic_coexistence/feeding_interactions/pass_features.csv.gz@21f386b',
       original_gate='same tower campaign; not additive', citation='10.7717/peerj.10591; Zenodo 4265167',
       prior_exposure='feeding interaction analyses (PCC11)')
for r in agg.itertuples():
    add([dict(source_id='A2:nouragues_passes_buzz', landscape_id='Nouragues', panel_id=r.site, station=r.site, period=None,
              method='acoustic', layer_native=r.layer, layer_rank=0 if r.layer == 'below' else 1, n_layers=2,
              height_lo_m=None, height_hi_m=None, taxon_original=r.species, given_key=code.get(r.species), count=r.passes,
              count_lo=None, count_hi=None, proportion=None, rate=None, presence=None, effort=r.nights, effort_unit='nights',
              effort_abs=None, effort_abs_unit=None, extra=json.dumps({'buzz_passes': int(r.buzz)}),
              origin_table='repo:pass_features.csv.gz', origin_key=f'{r.site}|{r.layer}|{r.species}')])
source(source_id='X:sabah_riparian', landscape_id=None, campaign_id='Sabah riparian points', method='acoustic', tier='X',
       representation='riparian points only', stack_group='Sabah', relation='non-vertical', record_unit='acoustic_pass',
       effort_status='n/a', layers='riparian_point', origin_table='repo:pass_features.csv.gz', original_gate='no vertical contrast',
       citation='', prior_exposure='PCC11')

# ------------------- Tier A+: Erasmy Bialowieza, all eight plots (DB holds plot E1 only)
er = pd.read_csv(ext / 'erasmy_species_act.csv.gz')
groups = sorted(EU_GROUPS)
taxa = [x for x in er.columns if x not in ('plot', 'plot_def', 'date', 'habitat', 'structure', 'height', 'temp.mean')]
order = ['low', 'mid', 'high']
for plot, g in er.groupby('plot_def'):
    tier = 'A2' if plot == 'E1' else 'A+'
    sid = f'{tier}:erasmy_{plot}'
    source(source_id=sid, landscape_id='Belarus_E1', campaign_id='acoustic_Belarus_E1' if plot == 'E1' else f'Erasmy_{plot}',
           method='acoustic', tier=tier, representation='detector_night_three_heights', stack_group=f'Erasmy_{plot}' if plot != 'E1' else 'acoustic_Belarus_E1',
           relation='same plot as cohort (E1)' if plot == 'E1' else 'new plot, same Bialowieza landscape',
           record_unit='active_minute_as_archived', effort_status='detector nights per station (nominal equal)',
           layers='low|mid|high', origin_table='repo:batter_vertical_db/reversal_v4/erasmy_species_act.csv.gz@fc1ab41',
           original_gate='E1 in cohort; other plots never admitted', citation='https://doi.org/10.5061/dryad.cjsxksn6m',
           prior_exposure='PCC10 gate check only (no fit)' if plot != 'E1' else 'development')
    st = g.groupby(['plot', 'structure', 'height'])
    for (station, structure, h), gg in st:
        n_n = len(gg)
        for t in taxa:
            add([dict(source_id=sid, landscape_id='Belarus_E1', panel_id=f'{plot}|{structure}|{gg.habitat.iloc[0]}',
                      station=station, period=f'{gg.date.min()}..{gg.date.max()}', method='acoustic', layer_native=h,
                      layer_rank=order.index(h), n_layers=3, height_lo_m=None, height_hi_m=None, taxon_original=t,
                      given_key=EU.get(t), count=float(gg[t].sum()), count_lo=None, count_hi=None, proportion=None,
                      rate=None, presence=None, effort=n_n, effort_unit='detector_nights', effort_abs=None,
                      effort_abs_unit=None, extra='group_label' if t in groups else None,
                      origin_table='repo:erasmy_species_act.csv.gz', origin_key=station)])

# ------------------- Tier B: counts / proportions / rates with effort unknown or unmatched
def simple_source(sid, lid, camp, method, tier, rep, relation, unit, eff, layers, table, gate, cite, exposure):
    source(source_id=sid, landscape_id=lid, campaign_id=camp, method=method, tier=tier, representation=rep, stack_group=camp,
           relation=relation, record_unit=unit, effort_status=eff, layers=layers, origin_table=table, original_gate=gate,
           citation=cite, prior_exposure=exposure)
def row(sid, lid, layer, rank, k, label, **kw):
    d = dict(source_id=sid, landscape_id=lid, panel_id=kw.pop('panel_id', 'pooled'), station=kw.pop('station', None),
             period=kw.pop('period', None), method=kw.pop('method', None), layer_native=layer, layer_rank=rank, n_layers=k,
             height_lo_m=kw.pop('height_lo_m', None), height_hi_m=kw.pop('height_hi_m', None), taxon_original=label,
             given_key=kw.pop('given_key', None), count=kw.pop('count', None), count_lo=kw.pop('count_lo', None),
             count_hi=kw.pop('count_hi', None), proportion=kw.pop('proportion', None), rate=kw.pop('rate', None),
             presence=kw.pop('presence', None), effort=kw.pop('effort', None), effort_unit=kw.pop('effort_unit', None),
             effort_abs=None, effort_abs_unit=None, extra=kw.pop('extra', None), origin_table=kw.pop('origin_table'),
             origin_key=kw.pop('origin_key', None))
    assert not kw, kw
    add([d])

# Iwokrama: percent of understorey-subset captures in lower vs upper nets
g = q('select * from exp_iwokrama')
simple_source('B:iwokrama', 'Iwokrama', 'Iwokrama_appendix', 'capture', 'B', 'percent_lower_upper', 'new landscape',
              'percent of individuals (subset of 46 sites)', 'unknown', 'lower|upper', 'exp_iwokrama',
              'rounded or effort unknown; ordinal only', 'Iwokrama appendix p663 (Lim & Engstrom)', 'vertical_congeners_v1, guianas forecast')
for r in g.itertuples():
    for lay, rank, p in [('lower', 0, r.lower_pct46), ('upper', 1, r.upper_pct46)]:
        if pd.notna(p):
            row('B:iwokrama', 'Iwokrama', lay, rank, 2, r.species, given_key=r.sp, proportion=float(p) / 100,
                extra=json.dumps({'total_all_methods': r.total79}), origin_table='exp_iwokrama', origin_key=str(r.page))
# Pakitza: counts in five absolute height bins
g = q('select * from exp_pakitza')
bins = [('h0_5', 0, 5), ('h6_10', 6, 10), ('h11_15', 11, 15), ('h16_20', 16, 20), ('h_gt20', 21, None)]
simple_source('B:pakitza', 'Pakitza', 'Pakitza_heights', 'capture', 'B', 'five_height_bins', 'new landscape', 'capture_record',
              'unknown per bin', 'h0_5|h6_10|h11_15|h16_20|h_gt20', 'exp_pakitza', 'rounded or effort unknown; ordinal only',
              'Pakitza (Manu) p596', 'vertical_congeners_v1')
for r in g.itertuples():
    for i, (col, lo, hi) in enumerate(bins):
        row('B:pakitza', 'Pakitza', col, i, 5, r.taxon_original, count=float(getattr(r, col)), height_lo_m=lo, height_hi_m=hi,
            extra=r.review, origin_table='exp_pakitza', origin_key=str(r.source_page))
# Yurubi
g = q('select * from aux_yurubi')
simple_source('B:yurubi', 'Yurubi', 'Vasquez_Parra_2015', 'capture', 'B', 'two_layer', 'new landscape', 'capture_record',
              'net-hours equal (720/720), net area unknown', 'lower|upper', 'aux_yurubi', 'B_net_area_unknown_abundant_taxa_only',
              'https://dialnet.unirioja.es/descarga/articulo/7399524.pdf', 'none recorded')
for r in g.itertuples():
    for lay, rank, v, lo, hi in [('lower', 0, r.lower_count, 0, 5), ('upper', 1, r.upper_count, 10, 20)]:
        row('B:yurubi', 'Yurubi', lay, rank, 2, r.taxon_original, count=float(v), effort=720.0, effort_unit='net_h',
            height_lo_m=lo, height_hi_m=hi, origin_table='aux_yurubi', origin_key=r.source_locator)
# Francis 1994 (Kuala Lompat, Sepilok)
g = q('select * from v7_francis_historical')
for lid, gg in g.groupby('landscape_id'):
    sid = f'B:francis_{lid}'
    simple_source(sid, lid, f'Francis1994_{lid}', 'capture', 'B', 'ground_subcanopy', 'new landscape', 'capture_record',
                  'net-nights known, timing nonmatched', 'ground|subcanopy', 'v7_francis_historical',
                  'historical_conditional_only', 'https://doi.org/10.1017/S0266467400008191', 'v7 conditional scores')
    for r in gg.itertuples():
        row(sid, lid, r.layer, 0 if r.layer == 'ground' else 1, 2, r.taxon_original, given_key=r.taxon_key, count=float(r.count),
            effort=r.effort_net_nights, effort_unit='net_nights', period=r.sampling_period, extra=r.height_note,
            origin_table='v7_francis_historical', origin_key=r.original_table)
# Andreozzi redwoods: printed composition (%) of identified passes per site-layer + count bounds
comp = q('select * from aux_andreozzi_composition'); bnd = q('select * from aux_andreozzi_bounds'); eff = q('select * from aux_andreozzi_effort')
m = comp.merge(bnd[['site', 'layer', 'taxon_code', 'filtered_count_min', 'filtered_count_max']], how='left').merge(
    eff[['site', 'layer', 'height_min_m', 'height_max_m', 'filtered_detector_nights', 'filtered_identified_passes']], how='left')
simple_source('B:andreozzi', 'Redwood_CA', 'Andreozzi_2019_2020', 'acoustic', 'B', 'ground_treetop_composition', 'new landscape (5 sites)',
              'percent of identified passes; count bounds', 'detector nights known per site-layer', 'ground|treetop', 'aux_andreozzi_*',
              'rounded_composition_not_count', eff.source_url.iloc[0], 'none recorded')
for r in m.itertuples():
    lo, hi = r.filtered_count_min, r.filtered_count_max
    row('B:andreozzi', 'Redwood_CA', r.layer, 0 if r.layer == 'ground' else 1, 2, r.taxon_as_published, panel_id=r.site,
        station=r.site, proportion=float(r.printed_pct) / 100 if pd.notna(r.printed_pct) else None,
        count_lo=lo, count_hi=hi, count=(float(lo) + float(hi)) / 2 if pd.notna(lo) and pd.notna(hi) else None,
        effort=r.filtered_detector_nights, effort_unit='detector_nights', height_lo_m=r.height_min_m, height_hi_m=r.height_max_m,
        origin_table='aux_andreozzi_composition', origin_key=r.source_locator)
# Menzel 2005 rates
g = q('select * from aux_menzel')
simple_source('B:menzel', 'SC_pine', 'Menzel2005', 'acoustic', 'B', 'calls_per_night_above_below', 'new landscape',
              'mean calls/night', 'rate (per detector night)', 'below|above', 'aux_menzel', 'auxiliary_rate_only',
              'Menzel et al. 2005 Table 3', 'multicontinent_observed_strata')
for r in g.itertuples():
    for lay, rank, v in [('below', 0, r.below_canopy_mean_calls_night), ('above', 1, r.above_canopy_mean_calls_night)]:
        row('B:menzel', 'SC_pine', lay, rank, 2, r.taxon_as_published, rate=float(v), effort_unit='per_detector_night',
            origin_table='aux_menzel', origin_key=r.source)
# Tanshi 2021 Nigeria (pooled Afi + Cross River), ground vs canopy mist nets
g = q('select * from v5_nigeria_source_counts')
simple_source('B:tanshi2021', 'Afi_CrossRiver', 'Tanshi2021', 'capture', 'B', 'ground_canopy_nets', 'new landscape (quarantined)',
              'capture_record', 'unknown; opportunistic net placement', 'ground|canopy', 'v5_nigeria_source_counts',
              'quarantine source-native only', 'https://doi.org/10.3161/15081109ACC2021.23.2.004', 'none recorded')
for r in g.itertuples():
    for lay, rank, v in [('ground', 0, r.ground), ('canopy', 1, r.canopy)]:
        row('B:tanshi2021', 'Afi_CrossRiver', lay, rank, 2, r.taxon_original, count=float(v), extra=json.dumps({'harp': int(r.harp)}),
            origin_table='v5_nigeria_source_counts', origin_key='Table 1')

# ------------------- Tier C: presence / incidence / modal stratum
g = q('select * from aux_whybird')
simple_source('C:whybird', 'Millaa_Millaa', 'Whybird1998', 'acoustic', 'C', 'three_microphone_heights', 'new landscape',
              'reported detected', 'n/a', 'ground|subcanopy|canopy', 'aux_whybird', 'auxiliary_presence_only',
              'Whybird 1998 Table 2', 'none recorded')
for r in g.itertuples():
    rank = ['ground', 'subcanopy', 'canopy'].index(r.stratum)
    row('C:whybird', 'Millaa_Millaa', r.stratum, rank, 3, r.taxon_label, presence=int(r.reported_detected),
        height_lo_m=float(r.microphone_height_m), height_hi_m=float(r.microphone_height_m), origin_table='aux_whybird',
        origin_key=r.source)
g = q('select * from exp_makiling_presence')
simple_source('C:gonzalez_makiling', 'Makiling', 'Gonzalez2020_Makiling', 'capture', 'C', 'three_layers_listed',
              'new campaign, cohort landscape', 'listed (+)', 'effort/year confounded', 'understorey|subcanopy|canopy',
              'exp_makiling_presence', 'presence only; no independent landscape', 'https://doi.org/10.3897/BDJ.8.e56999', 'none recorded')
for r in g.itertuples():
    rank = ['understorey', 'subcanopy', 'canopy'].index(r.layer)
    row('C:gonzalez_makiling', 'Makiling', r.layer, rank, 3, r.taxon_original, presence=int(r.listed) if r.listed else None,
        period=r.period, origin_table='exp_makiling_presence', origin_key=r.locator)
g = q('select * from macro_kenya2023_table3')
simple_source('C:kenya_meru', 'Meru', 'Rainho_Meru_2016_17', 'acoustic', 'C', 'ground_mast20_mast35', 'new landscape (semi-arid, nonforest)',
              'incidence', 'nonpaired sites', 'ground_acoustic|mast20|mast35', 'macro_kenya2023_table3',
              'semi-arid auxiliary incidence; blanks not absence', 'https://doi.org/10.3390/biology12081116', 'none recorded')
for r in g.itertuples():
    for i, col in enumerate(['ground_acoustic', 'mast20', 'mast35']):
        v = str(getattr(r, col)).strip()
        if v in ('x', '[x]'):
            row('C:kenya_meru', 'Meru', col, i, 3, r.taxon_original, presence=1, height_lo_m=[0, 20, 35][i],
                height_hi_m=[0, 20, 35][i], extra='indistinguishable Mops group' if v == '[x]' else None,
                origin_table='macro_kenya2023_table3', origin_key=r.source_locator)
g = q('select * from v7_simandou_method_incidence')
simple_source('C:simandou', 'Simandou', 'Fahr_Ebigbo2004', 'capture', 'C', 'ground_canopy_nets_detected', 'new landscape',
              'detected', 'ground 166.4 vs canopy 28.4 net-h (canopy lowland only)', 'ground|canopy', 'v7_simandou_method_incidence',
              'new_incidence_only', 'RAP Bulletin 35 Tables 6.1-6.3', 'none recorded')
for r in g.itertuples():
    for lay, rank, v in [('ground', 0, r.ground_detected), ('canopy', 1, r.canopy_detected)]:
        if v == 1:
            row('C:simandou', 'Simandou', lay, rank, 2, r.taxon_original, presence=1, extra=json.dumps({'total': int(r.total)}),
                origin_table='v7_simandou_method_incidence', origin_key=r.source_locator)
g = pd.read_csv(ext / 'malaysia_observed_bands.csv')
simple_source('C:hodgkison_bands', 'Kuala_Lompat', 'Hodgkison2004', 'capture', 'C', 'modal_capture_stratum',
              'new campaign (Krau), not Francis', 'published modal stratum', 'n/a', '<10m|10-20m',
              'repo:multicontinent_strata_profiles/malaysia_observed_bands.csv@75c545f', 'not scored in SDM',
              'https://doi.org/10.1017/S0266467404001737', 'multicontinent_strata_profiles')
for r in g.itertuples():
    rank = ['<10m', '10-20m'].index(r.modal_capture_stratum)
    row('C:hodgkison_bands', 'Kuala_Lompat', r.modal_capture_stratum, rank, 2, r.species_as_reported, presence=1,
        extra=json.dumps({'modal': True, 'current_name': r.current_peninsular_name, 'clutter': r.reported_association_with_clutter}),
        origin_table='malaysia_observed_bands', origin_key='Hodgkison2004')
g = q("select * from macro_pounsin2018_site_stratum where status like 'single_reported%'")
SCODE = {'S1': (0, 0, 7), 'S2': (1, 7, 15), 'S3': (2, 15, 20), 'S4': (3, 20, None)}
for forest, gg in g[g.strata_reported.str.startswith('S')].groupby('forest'):
    lid = 'Hulu_Terengganu' if 'Hulu' in forest else 'Setiu_Wetland'
    sid = f'C:pounsin_{lid}'
    simple_source(sid, lid, 'Pounsin2018', 'capture', 'C', 'single_reported_mist_stratum', 'new landscape', 'captures in the one stratum reported',
                  'unknown', 'S1|S2|S3|S4', 'macro_pounsin2018_site_stratum', 'auxiliary; prose/table conflicts',
                  'https://doi.org/10.21315/tlsr2018.29.1.4', 'none recorded')
    for r in gg.itertuples():
        rank, lo, hi = SCODE[r.strata_reported]
        row(sid, lid, r.strata_reported, rank, 4, r.taxon_original, presence=1, count=float(r.site_total), panel_id=r.site,
            station=r.site, height_lo_m=lo, height_hi_m=hi, origin_table='macro_pounsin2018_site_stratum', origin_key=r.locator)

# ------------------- Tier M (margins only), G (GPS), X (non-vertical): registered, no rows
M = [('M:duco2023', 'Philippines (Luzon, Mindanao)', 'Duco2023', 'layer and species margins only (15,332 captures)', 'v4_duco_*'),
     ('M:trinidad2005', 'Trinidad', 'Clarke2005', 'site x layer capture margins only', 'v4_trinidad_effort_margins'),
     ('M:hodgkison_layers', 'Kuala_Lompat', 'Hodgkison2004', '3 layer efforts, cover; Fig 4 rates for 5 species', 'v7_hodgkison_layers'),
     ('M:zubaid1994', 'Malaysia', 'Zubaid1994', 'layer effort and richness (Vert-Strata-Meta)', 'v7_zubaid_meta_margins'),
     ('M:tanshi2019', 'Nigeria (south)', 'Tanshi2019', 'site totals; canopy-only sites A2,B2', 'macro_nigeria2019_*'),
     ('M:mohagan2018', 'Philippines (Kalatungan)', 'Mohagan2018', 'elevation bands, not net height', 'v7_source_audit'),
     ('M:villancio2021', 'Philippines (Dinagat)', 'Villancio2021', 'locality presence, not net height', 'v7_source_audit'),
     ('M:nowak2018', 'Gola / Odzala', 'Nowak2018', 'canopy+ground design; raw register not recovered', 'v7_source_audit'),
     ('M:basham2023', 'global (22 bat studies)', 'Basham2023', 'community aggregates, no species field', 'Vert-Strata-Meta')]
for sid, lid, camp, what, tab in M:
    source(source_id=sid, landscape_id=None, campaign_id=camp, method='capture', tier='M', representation=what,
           stack_group=camp, relation=lid, record_unit='margins', effort_status='see table', layers='', origin_table=tab,
           original_gate='not species x layer', citation='', prior_exposure='')
gps = pd.read_csv(ext / 'i3d_gps_sources.csv')
for r in gps.itertuples():
    source(source_id=f'G:{r.source_id}', landscape_id=None, campaign_id=r.source_id, method='gps', tier='G',
           representation=f'{r.taxon}; {r.height_field}; {r.datum}', stack_group=r.source_id, relation='individual tracks',
           record_unit='fix', effort_status='n/a', layers='continuous height', origin_table='repo:integrated_3d_sdm/gps_sources.csv',
           original_gate=r.status, citation=str(r.url), prior_exposure='biological effect translation runs')
aux = pd.read_csv(ext / 'i3d_auxiliary_sources.csv')
for r in aux.itertuples():
    if r.source in ('ATLANTIC BATS', 'MD3E GBIF', 'Guyana', 'Cerrado', 'ChiroXingu', 'Lopez-Baucells BDFFP', 'PHYLACINE', 'GEDI V95B'):
        source(source_id=f'X:{r.source}', landscape_id=None, campaign_id=r.source, method=r.method, tier='X',
               representation=r.audited_support, stack_group=r.source, relation='non-vertical or covariate', record_unit='',
               effort_status='', layers='', origin_table='repo:integrated_3d_sdm/auxiliary_sources.csv', original_gate=r.admission_boundary,
               citation=r.citation, prior_exposure='')

# ---------------------------------------------------------------- assemble
obs = pd.DataFrame(OBS)
src = pd.DataFrame(SRC)
assert obs.source_id.isin(src.source_id).all()
keys = [resolve(l, s_, gk) for l, s_, gk in zip(obs.taxon_original, obs.source_id, obs.given_key)]
obs['taxon_key'] = [k[0] for k in keys]
obs['key_rule'] = [k[1] for k in keys]
obs['concept_key'] = [k[2] for k in keys]
obs['concept_rule'] = [k[3] for k in keys]
for col in ['count', 'count_lo', 'count_hi', 'proportion', 'rate', 'presence', 'effort', 'effort_abs', 'height_lo_m', 'height_hi_m']:
    num = pd.to_numeric(obs[col], errors='coerce')
    bad = obs[col].notna() & num.isna()
    if bad.any():
        obs.loc[bad, 'extra'] = (obs.loc[bad, 'extra'].fillna('') + f' {col}_text=' + obs.loc[bad, col].astype(str)).str.strip()
    obs[col] = num
obs['layer_rel'] = np.where(obs.n_layers > 1, obs.layer_rank / (obs.n_layers - 1), np.nan)
tiers = src.set_index('source_id').tier
obs['tier'] = obs.source_id.map(tiers)
obs.insert(0, 'obs_id', range(1, len(obs) + 1))
obs = obs.drop(columns=['given_key'])
tax = (obs.groupby(['taxon_original', 'taxon_key', 'key_rule', 'concept_key', 'concept_rule'], dropna=False)
          .agg(rows=('obs_id', 'size'), sources=('source_id', lambda x: ';'.join(sorted(set(x))))).reset_index())
fc = q('select * from species_feature_coverage').set_index('taxon_key')
tax['in_frozen_208'] = tax.taxon_key.isin(fc.index)
tax['note'] = tax.concept_key.map(NOTE)
src = src.merge(obs.groupby('source_id').agg(obs_rows=('obs_id', 'size'), taxa=('concept_key', 'nunique')).reset_index(), how='left')
src = src.merge(land[['landscape_id', 'country', 'region']], how='left')

obs.to_sql('int_layer_obs', c, index=False)
src.to_sql('int_source', c, index=False)
tax.to_sql('int_taxon', c, index=False)
land.to_sql('int_landscape', c, index=False)
c.execute('create index int_obs_src on int_layer_obs(source_id)')
c.execute('create index int_obs_key on int_layer_obs(concept_key)')
# One-representation-per-campaign view: the default analysis frame (A + A+ + B + C; A2 excluded)
c.execute("""create view int_default_frame as select o.* from int_layer_obs o
             where o.tier in ('A','A+','B','C')""")
assert c.execute('pragma integrity_check').fetchone()[0] == 'ok'
c.commit()
summ = src.groupby('tier').agg(sources=('source_id', 'size'), rows=('obs_rows', 'sum')).to_dict('index')
print(json.dumps({'obs_rows': len(obs), 'sources': len(src), 'tiers': summ}, indent=1, default=str))
