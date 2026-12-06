"""Independent replay of the pinned B60B primary output.

Usage: python stage_b60b_independent_replay.py ARTIFACT_DIR RANGE_ZIP REPORT_JSON
ARTIFACT_DIR must contain b60b.zip and its extracted members. This script does
not import the production code and generates no new randomization/bootstrap
draws. It reconstructs primary endpoints from range incidence, refits the fixed
primary and held-fold models, and re-scores the archived stochastic draws.
"""
from pathlib import Path
from collections import defaultdict, Counter
import argparse, hashlib, io, itertools, json, zipfile
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('artifact_dir', type=Path)
parser.add_argument('range_zip', type=Path)
parser.add_argument('report_json', type=Path)
args = parser.parse_args()
root = args.artifact_dir
checks = {}

def digest(b):
    return hashlib.sha256(b).hexdigest()

def check(name, actual, expected, tol=1e-9):
    actual, expected = np.asarray(actual, float), np.asarray(expected, float)
    assert actual.shape == expected.shape, (name, 'shape')
    assert np.isfinite(actual).all() and np.isfinite(expected).all(), (name, 'finite')
    error = float(np.max(abs(actual-expected), initial=0.))
    assert error < tol, (name, error, tol)
    checks[name] = max(error, checks.get(name, 0.))

artifact_bytes = (root/'b60b.zip').read_bytes()
artifact_hash = digest(artifact_bytes)
assert artifact_hash == '9f218fcfea3ec655902ecce4853976be94466489a7c332735d94fce583ca8864'
members = {}
with zipfile.ZipFile(io.BytesIO(artifact_bytes)) as z:
    assert z.testzip() is None
    for info in z.infolist():
        if info.is_dir():
            continue
        p = Path(info.filename)
        assert not p.is_absolute() and '..' not in p.parts
        raw = z.read(info)
        assert raw == (root/p).read_bytes(), ('archive/extracted bytes', str(p))
        members[str(p)] = digest(raw)

raw_range = args.range_zip.read_bytes()
assert digest(raw_range) == '1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f'
with zipfile.ZipFile(io.BytesIO(raw_range)) as z:
    assert z.testzip() is None
    found = [n for n in z.namelist() if Path(n).name == 'all_bat_range_cache.npz']
    assert len(found) == 1
    npz_bytes = z.read(found[0])
assert digest(npz_bytes) == 'dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8'
with np.load(io.BytesIO(npz_bytes), allow_pickle=False) as z:
    range_names, range_family, range_genus = z['names'], z['family'], z['genus']
    assert tuple(z['shape']) == (142,360) and int(z['epsg']) == 6933
    incidence = np.unpackbits(z['packed'], axis=1, count=51120).astype(bool)
assert incidence.shape == (1141,51120)
assert incidence.sum() == 335117 and incidence.any(0).sum() == 15206
assert incidence.any(1).all() and len(set(range_names)) == 1141

result = json.loads((root/'result.json').read_text())
primary = result['arms']['primary']
cells = pd.read_csv(root/'primary_cells.csv.gz')
catalogue = pd.read_csv(root/'joint_trait_source_catalogue.csv', keep_default_na=False)
pair_export = pd.read_csv(root/'primary_pair_influences.csv')
assert len(cells) == 638 and cells.parent_id.is_unique and len(catalogue) == 60
assert catalogue.species.is_unique
names = catalogue.species.to_list()
name_index = {name:i for i,name in enumerate(names)}
range_index = {name:i for i,name in enumerate(range_names)}
ix = np.array([range_index[n] for n in names])
assert np.array_equal(catalogue.family, range_family[ix])
assert np.array_equal(catalogue.genus, range_genus[ix])
traits = catalogue[['AR_z','WL_z','EO_z','CD_z']].to_numpy(float)
assert np.isfinite(traits).all()
ids = cells.parent_id.to_numpy(int)
assert np.array_equal(ids, cells.row*360+cells.col)
present = incidence[ix][:,ids].T
counts = present.sum(1)
check('raw_range_matched_taxa', counts, cells.matched_taxa)
check('raw_range_total_richness', incidence[:,ids].sum(0), cells.richness)
check('raw_range_matched_fraction', counts/incidence[:,ids].sum(0), cells.matched_fraction)
assert (counts >= 5).all() and (cells.matched_fraction >= .25).all()
active = np.flatnonzero(present.any(0))
assert np.array_equal(present.any(0), catalogue.active_B60B_primary.to_numpy(bool))
profiles = [tuple(json.loads(s)) for s in catalogue.coarse_profile]
family_profile = [(str(catalogue.iloc[i].family), profiles[i]) for i in range(60)]
reference_profile = [(family_profile[i], catalogue.iloc[i].acoustic_references) for i in range(60)]

def distance(i, j):
    squared = (traits[i]-traits[j])**2
    return np.array([squared[0]+squared[1], squared[2]+squared[3]])

def donor_expectations(labels):
    pools = defaultdict(list)
    for i in active:
        pools[labels[i]].append(int(i))
    expected = {}
    for a,b in itertools.combinations_with_replacement(pools,2):
        donors = list(itertools.combinations(pools[a],2)) if a == b else list(itertools.product(pools[a],pools[b]))
        expected[tuple(sorted((a,b)))] = np.mean([distance(i,j) for i,j in donors],axis=0) if donors else np.zeros(2)
    return pools, expected

pools, block_expectation = donor_expectations(family_profile)
reference_pools, reference_expectation = donor_expectations(reference_profile)
observed = np.zeros((len(cells),2))
expected = np.zeros_like(observed)
expected_reference = np.zeros_like(observed)
cell_pairs = []
pair_cells = defaultdict(list)
for row, species in enumerate(present):
    indices = np.flatnonzero(species)
    k = len(indices)
    mass = 1/(k*(k-1))
    pairs = list(itertools.combinations(map(int,indices),2))
    cell_pairs.append(pairs)
    for i,j in pairs:
        observed[row] += mass*distance(i,j)
        expected[row] += mass*block_expectation[tuple(sorted((family_profile[i],family_profile[j])))]
        expected_reference[row] += mass*reference_expectation[tuple(sorted((reference_profile[i],reference_profile[j])))]
        pair_cells[i,j].append((row,mass))
check('scalar_pair_observed_endpoints', observed, cells[['observed_wing','observed_acoustic']])
check('scalar_pair_expected_endpoints', expected, cells[['expected_wing','expected_acoustic']])
residual = observed-expected
contrast = residual[:,1]-residual[:,0]
check('raw_pair_residual_endpoints', residual, cells[['excess_wing','excess_acoustic']])
check('raw_pair_contrast', contrast, cells.contrast)
assert len(pair_cells) == primary['pair_count'] == len(pair_export) == 146

columns = ['RH98','cover','log1p_PAI','mean_foliage_height','log_integrated_pavd','log_native_count',
           'land_fraction','land_area_m2','bio1','bio4','bio5','bio6','bio12','bio15','npp',
           'forest_fraction','x','y','abs_latitude','between_js','horizontal_entropy',
           'log_all_richness','log_matched_richness','matched_fraction','within_entropy']
retained = [c for c in columns if c != 'land_area_m2']
endpoints = ['observed_wing','observed_acoustic','expected_wing','expected_acoustic',
             'excess_wing','excess_acoustic','contrast']
Y = np.column_stack([observed,expected,residual,contrast])
region_names = sorted(cells.region.unique())
assert region_names == ['Europe','North_America']

def block_labels(d, width):
    return [(int(r)//width,int(c)//width) for r,c in zip(d.row,d.col)]

def geographic_weights(d):
    labels = block_labels(d,5)
    count = Counter(labels)
    return np.array([1/(len(count)*count[b]) for b in labels])

def standardized_design(d, w, cols):
    x = d[cols].to_numpy(float)
    mu = np.sum(w[:,None]*x,axis=0)
    scale = np.sqrt(np.sum(w[:,None]*(x-mu)**2,axis=0))
    assert (scale > 1e-12).all()
    return np.column_stack([np.ones(len(d)),(x-mu)/scale]), mu, scale

region_replay = {}
influence = {}
combined_weights = np.zeros(len(cells))
pair_influence = {region:defaultdict(float) for region in region_names}
for region in region_names:
    take = cells.region.eq(region).to_numpy()
    index = np.flatnonzero(take)
    d = cells.loc[take]
    w = geographic_weights(d)
    combined_weights[index] = w/len(region_names)
    check(region+'_exported_weights', cells.loc[take,'weight'].to_numpy(), w/len(region_names))
    xfull,_,_ = standardized_design(d,w,columns)
    check(region+'_affine_duplicate', xfull[:,1+columns.index('land_area_m2')], xfull[:,1+columns.index('land_fraction')],tol=1e-11)
    X,_,_ = standardized_design(d,w,retained)
    assert np.linalg.matrix_rank(X*np.sqrt(w)[:,None]) == X.shape[1] == 25
    position = 1+retained.index('within_entropy')
    f = X[:,position]
    controls = np.delete(X,position,axis=1)
    fitted_f = controls@np.linalg.lstsq(controls*np.sqrt(w)[:,None],f*np.sqrt(w),rcond=None)[0]
    residual_f = f-fitted_f
    h = w*residual_f/np.sum(w*residual_f**2)
    influence[region] = (index,h)
    slopes = h@Y[index]
    check(region+'_FWL_slopes',slopes,[primary['regions'][region]['slopes'][s] for s in endpoints])
    check(region+'_weighted_means',w@Y[index],[primary['regions'][region]['means'][s] for s in endpoints])
    region_replay[region] = dict(zip(endpoints,map(float,slopes)))
    for row, hi in zip(index,h):
        factor = hi/(counts[row]*(counts[row]-1))
        for pair in cell_pairs[row]:
            pair_influence[region][pair] += factor
check('combined_geographic_weights',combined_weights.sum(),1.)
mean_slopes = {key:float(np.mean([v[key] for v in region_replay.values()])) for key in endpoints}
check('equal_region_slopes',[mean_slopes[s] for s in endpoints],[primary['mean_slopes'][s] for s in endpoints])
combined_influence = {p:sum(pair_influence[r][p] for r in region_names)/len(region_names) for p in pair_cells}
for row in pair_export.itertuples():
    pair = (name_index[row.species_a],name_index[row.species_b])
    assert pair in pair_cells
    i,j = pair
    check('pair_distances',distance(i,j),[row.wing_distance,row.acoustic_distance])
    E = block_expectation[tuple(sorted((family_profile[i],family_profile[j])))]
    check('pair_expected_distances',E,[row.expected_wing_distance,row.expected_acoustic_distance])
    check('pair_geographic_mass',sum(combined_weights[cell]*mass for cell,mass in pair_cells[pair]),row.mean_pair_axis_weight)
    check('mean_pair_influence',combined_influence[pair],row.mean_slope_coefficient)
    for region in region_names:
        check(region+'_pair_influence',pair_influence[region][pair],getattr(row,region+'_slope_coefficient'))
pair_statistic = 0.
reference_expected_statistic = 0.
for pair,c in combined_influence.items():
    i,j = pair
    E = block_expectation[tuple(sorted((family_profile[i],family_profile[j])))]
    ER = reference_expectation[tuple(sorted((reference_profile[i],reference_profile[j])))]
    delta = distance(i,j)-E
    pair_statistic += c*(delta[1]-delta[0])
    reference_expected_statistic += c*((ER[1]-ER[0])-(E[1]-E[0]))
check('pair_statistic_vs_FWL',pair_statistic,mean_slopes['contrast'])
check('reference_exact_expectation',reference_expected_statistic,primary['reference_null']['exact_expected_statistic'])
nonzero = [p for p,c in combined_influence.items() if abs(c)>1e-14]
involved = set(itertools.chain.from_iterable(nonzero))
null_support = {}
for label,pool in [('null',pools),('reference_null',reference_pools)]:
    movable = [a for a in pool.values() if len(a)>1 and len({tuple(traits[i]) for i in a})>1 and involved.intersection(a)]
    s = {'movable_blocks':len(movable),'movable_taxa':sum(map(len,movable)),'nonzero_pair_coefficients':len(nonzero)}
    for key,value in s.items():
        assert value == primary[label][key]
    null_support[label] = s

null = pd.read_csv(root/'primary_null.csv')
assert len(null) == 1999
check('stored_null_domain_closure',null.mean_acoustic-null.mean_wing,null.mean_contrast)
check('stored_null_region_closure',null[[r+'_contrast' for r in region_names]].mean(axis=1),null.mean_contrast)
null_values = null.mean_contrast.to_numpy()
exact_null = 0.
exceedances = int(np.sum(abs(null_values-exact_null) >= abs(pair_statistic-exact_null)-1e-12))
pvalue = (exceedances+1)/(len(null_values)+1)
check('archived_primary_p',pvalue,primary['null']['p_two_sided'])
assert exceedances == primary['null']['extreme_draws']
check('archived_null_summary',[null_values.mean(),null_values.std(),*np.quantile(null_values,[.025,.975])],
      [primary['null']['null_mean'],primary['null']['null_sd'],*primary['null']['null_interval']])
assert len(np.unique(np.round(null_values,12))) == primary['null']['distinct_statistics']

boot = pd.read_csv(root/'primary_bootstrap.csv')
assert len(boot) == 1999
joint = np.logical_and.reduce([boot[r+'_valid'].to_numpy(bool) for r in region_names])
assert np.array_equal(joint,boot.joint_valid)
assert int(joint.sum()) == primary['bootstrap']['joint_valid_draws']
for r in region_names:
    valid = boot[r+'_valid'].to_numpy(bool)
    assert int(valid.sum()) == primary['bootstrap']['regions'][r]['valid_draws']
    check(r+'_stored_bootstrap_closure',boot.loc[valid,r+'_acoustic']-boot.loc[valid,r+'_wing'],boot.loc[valid,r+'_difference'])
check('stored_bootstrap_mean_closure',boot.loc[joint,[r+'_difference' for r in region_names]].mean(axis=1),boot.loc[joint,'mean_difference'])
bootstrap_interval = np.quantile(boot.loc[joint,'mean_difference'],[.025,.975])
check('archived_bootstrap_interval',bootstrap_interval,primary['bootstrap']['mean_contrast_interval'])
for domain in ['wing','acoustic']:
    check('archived_bootstrap_'+domain+'_interval',np.quantile(boot.loc[joint,'mean_'+domain],[.025,.975]),primary['bootstrap']['domain_intervals'][domain])

folds = pd.read_csv(root/'primary_spatial_folds.csv')
predictions = pd.read_csv(root/'primary_held_predictions.csv.gz')
assert len(folds) == 28 and len(predictions) == 638
assert not predictions.duplicated(['region','parent_id']).any()
assert folds.status.eq('COMPUTED').all()
cv_region = {}
fold_scores = []
for region in region_names:
    original = cells.loc[cells.region.eq(region)].copy()
    original_y = contrast[cells.region.eq(region).to_numpy()]
    full_labels = np.array([r//10*1000+c//10 for r,c in zip(original.row,original.col)])
    assert len(np.unique(full_labels)) == primary['spatial_cv']['regions'][region]['eligible_folds']
    for held in np.unique(full_labels):
        train, test = full_labels!=held,full_labels==held
        train_data, test_data = original.loc[train],original.loc[test]
        wtrain, wtest = geographic_weights(train_data),geographic_weights(test_data)
        X,mu,scale = standardized_design(train_data,wtrain,retained)
        Xtest = np.column_stack([np.ones(test.sum()),(test_data[retained].to_numpy()-mu)/scale])
        assert np.linalg.matrix_rank(X*np.sqrt(wtrain)[:,None]) == X.shape[1]
        assert len(train_data)-X.shape[1] >= 20
        assert np.linalg.cond(X*np.sqrt(wtrain)[:,None]) <= 1e8
        exclude_f = [j for j in range(X.shape[1]) if j != 1+retained.index('within_entropy')]
        outputs = []
        for sub in [exclude_f,list(range(X.shape[1]))]:
            coefficients = np.linalg.lstsq(X[:,sub]*np.sqrt(wtrain)[:,None],original_y[train]*np.sqrt(wtrain),rcond=None)[0]
            outputs.append(Xtest[:,sub]@coefficients)
        stored = predictions.loc[predictions.region.eq(region)&predictions.held_block10.eq(held)].set_index('parent_id').loc[test_data.parent_id]
        check('held_observed_target',stored.observed_difference,original_y[test])
        check('held_test_weights',stored.test_weight,wtest)
        check('independent_M0_held_prediction',stored.prediction_M0,outputs[0],tol=2e-8)
        check('independent_M1_held_prediction',stored.prediction_M1,outputs[1],tol=2e-8)
        mse = [float(wtest@((original_y[test]-p)**2)) for p in outputs]
        gain = mse[0]-mse[1]
        f = folds.loc[folds.region.eq(region)&folds.held_block10.eq(held)].iloc[0]
        check('paired_fold_losses',mse+[gain],[f.M0_MSE,f.M1_MSE,f.gain],tol=2e-8)
        fold_scores.append({'region':region,'block10':int(held),'M0_MSE':mse[0],'M1_MSE':mse[1],'gain':gain,'cells':int(test.sum())})
    reg = [f for f in fold_scores if f['region']==region]
    m0,m1 = np.mean([[f['M0_MSE'],f['M1_MSE']] for f in reg],axis=0)
    positivity = sum(f['gain']>0 for f in reg)
    coverage = sum(f['cells'] for f in reg)/len(original)
    cv_region[region] = {'M0_MSE':float(m0),'M1_MSE':float(m1),'gain':float(m0-m1),
                         'positive_folds':positivity,'valid_folds':len(reg),'held_cell_coverage':coverage}
    e = primary['spatial_cv']['regions'][region]
    check(region+'_CV_summary',[m0,m1,m0-m1,positivity,len(reg),coverage],
          [e['M0_MSE'],e['M1_MSE'],e['gain'],e['positive_folds'],e['valid_folds'],e['held_cell_coverage']],tol=2e-8)
overall_cv = {key:float(np.mean([v[key] for v in cv_region.values()])) for key in ['M0_MSE','M1_MSE','gain']}
check('equal_region_CV',[overall_cv[k] for k in ['M0_MSE','M1_MSE','gain']],
      [primary['spatial_cv']['equal_region'][k] for k in ['M0_MSE','M1_MSE','gain']],tol=2e-8)
positive = sum(f['gain']>0 for f in fold_scores)
assert positive == primary['spatial_cv']['positive_folds'] == 12
cv_pass = all(v['valid_folds']>=8 and v['held_cell_coverage']>=.8 and v['gain']>0 for v in cv_region.values()) and positive/len(fold_scores)>=2/3
assert cv_pass == primary['spatial_cv']['screen_pass'] == result['decision']['spatial_increment_screen']
direction = np.sign(mean_slopes['contrast'])
same_direction = direction!=0 and all(np.sign(v['contrast'])==direction for v in region_replay.values())
association = bool(pvalue<=.05 and joint.sum()>=1900 and np.all(bootstrap_interval*direction>0) and same_direction)
assert association == result['decision']['limited_region_association_screen']
assert same_direction == result['decision']['all_regional_directions_agree']
assert (len(region_names)>=4) == result['decision']['broad_geographic_support']

report = {'status':'PASS','artifact_sha256':artifact_hash,'member_sha256':members,
          'range_archive_sha256':digest(raw_range),'range_member_sha256':digest(npz_bytes),
          'scope':'Independent primary replay from the raw pinned range incidence cache, exported standardized traits and exported environmental cells; no production imports.',
          'recomputed':['Primary mapped species counts and total richness from raw incidence masks',
                        'All 638 primary observed and expected per-axis distinct-pair disparities by explicit scalar pair sums',
                        'Exact active family-profile and reference-restricted donor-distance expectations',
                        'Regional partial slopes by weighted Frisch-Waugh-Lovell residualization',
                        'Species-pair geographic weights and regression influence coefficients',
                        'All 28 paired held-fold predictions using independently fitted weighted least squares',
                        'Held losses, fold/region aggregation and all decision gates'],
          'stored_draw_checks':['Re-rank the existing 1999 global label-randomization statistics',
                                'Check archived bootstrap regional/domain closure, joint validity and percentile intervals'],
          'not_recomputed':['Raw wing/acoustic source extraction or standardization',
                            'GEDI, climate or MODIS environment derivation',
                            'Monte Carlo permutation assignments and bootstrap resampling assignments',
                            'Secondary-arm effects or raster pixel readback'],
          'cells':len(cells),'active_taxa':len(active),'mapped_pairs':len(pair_cells),
          'regional_slopes':region_replay,'mean_slopes':mean_slopes,
          'pair_statistic':pair_statistic,'reference_expected_statistic':reference_expected_statistic,
          'null_support':null_support,'null_extremes':exceedances,'null_draws':len(null),'p_two_sided':pvalue,
          'bootstrap_joint_valid':int(joint.sum()),'bootstrap_interval':bootstrap_interval.tolist(),
          'cv_regions':cv_region,'cv_equal_region':overall_cv,'paired_valid_folds':len(fold_scores),
          'positive_folds':positive,'association_screen':association,'spatial_increment_screen':bool(cv_pass),
          'broad_geographic_support':len(region_names)>=4,'max_abs_error':max(checks.values()),'checks':checks}
args.report_json.parent.mkdir(parents=True,exist_ok=True)
args.report_json.write_text(json.dumps(report,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['member_sha256','checks','regional_slopes','recomputed','stored_draw_checks','not_recomputed']},indent=2))
