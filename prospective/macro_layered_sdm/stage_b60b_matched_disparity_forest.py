"""B60B frozen matched-domain disparity / foliage analysis.
Usage: python stage_b60b_matched_disparity_forest.py INPUT_DIR OUTPUT_DIR prepare|score
No hypothetical bat height allocations or raw range-mask redistribution.
"""
from pathlib import Path
import hashlib, io, itertools, json, sys, zipfile
import numpy as np
import pandas as pd
import stage_b60b_spatial as spatial

ROOT, OUT = map(Path, sys.argv[1:3])
MODE = sys.argv[3]
OUT.mkdir(parents=True, exist_ok=True)
N = 1999
AUDIT, RECEIPTS = {}, {}
COLS = ['RH98','cover','log1p_PAI','mean_foliage_height','log_integrated_pavd',
        'log_native_count','land_fraction','land_area_m2','bio1','bio4','bio5','bio6',
        'bio12','bio15','npp','forest_fraction','x','y','abs_latitude','between_js',
        'horizontal_entropy','log_all_richness','log_matched_richness',
        'matched_fraction','within_entropy']

def require(ok, message):
    if not bool(ok):
        raise ValueError(message)

def scalar(x):
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(str(type(x)))

def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, default=scalar)+'\n')

def emit(tag, value):
    print(tag, json.dumps(value, allow_nan=False, default=scalar), flush=True)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def close(tag, a, b, tol=1e-9):
    a, b = np.asarray(a, float), np.asarray(b, float)
    require(a.shape == b.shape and np.array_equal(np.isnan(a), np.isnan(b)), tag+' shape/NA')
    m = ~np.isnan(a)
    require(np.isfinite(a[m]).all() and np.isfinite(b[m]).all(), tag+' finite')
    error = float(np.max(np.abs(a[m]-b[m]), initial=0))
    require(error < tol, tag+' error '+str(error))
    AUDIT[tag] = max(error, AUDIT.get(tag, 0.))

def archive(filename, pin, members):
    raw = (ROOT/filename).read_bytes()
    require(sha(raw) == pin, filename+' archive SHA256')
    result = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, filename+' CRC')
        for name in members:
            hits = [k for k in z.namelist() if k == name or k.endswith('/'+name)]
            require(len(hits) == 1, name+' unique member')
            result[name] = z.read(hits[0])
    RECEIPTS[filename] = {'archive_sha256': pin, 'members': {k:sha(v) for k,v in result.items()}}
    return result

def csv(raw, gzip=False):
    return pd.read_csv(io.BytesIO(raw), compression='gzip' if gzip else None)

T = archive('b60a.zip', 'aa3859809cfa68cc96dc73bd3e2f7c4601925b31c2f638b34ab0225e5c083bd2',
            ['joint_trait_source_catalogue.csv','all_native_support.csv.gz','primary_cell_joint_FD.csv.gz','result.json'])
V = archive('atlas.zip', '61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1',
            ['forest_environment_original.csv.gz','release_verification.json'])
R = archive('range.zip', '1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f', ['all_bat_range_cache.npz'])
require(json.loads(V['release_verification.json'])['status'] == 'PASS', 'B58V verified release')
require(sha(R['all_bat_range_cache.npz']) == 'dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8', 'range member')
with np.load(io.BytesIO(R['all_bat_range_cache.npz']), allow_pickle=False) as z:
    names0, fam0, gen0, tr = (z[k] for k in ['names','family','genus','transform'])
    require(tuple(z['shape']) == (142,360) and int(z['epsg']) == 6933, 'native grid')
    M0 = np.unpackbits(z['packed'], axis=1, count=51120).astype(bool)
require(M0.shape == (1141,51120) and len(set(names0)) == 1141 and M0.sum() == 335117
        and M0.any(0).sum() == 15206 and M0.any(1).all(), 'range census')
cat = csv(T['joint_trait_source_catalogue.csv'])
require(len(cat) == 60 and cat.species.is_unique, 'joint source roster')
lookup = {str(n):i for i,n in enumerate(names0)}
ix = np.array([lookup[n] for n in cat.species])
require(np.array_equal(cat.family, fam0[ix]) and np.array_equal(cat.genus, gen0[ix]), 'exact taxonomy')
names = cat.species.to_numpy()
traits = cat[['AR_z','WL_z','EO_z','CD_z']].to_numpy(float)
require(np.isfinite(traits).all(), 'four measured standardized axes')
profiles = [tuple(json.loads(s)) for s in cat.coarse_profile]
require(all(p[0] in ['A','Ar','G','S'] and min(p[1:]) >= 0 and abs(sum(p[1:])-1) < 1e-10 for p in profiles), 'literal profiles')
block_keys = [(str(f), p) for f,p in zip(cat.family, profiles)]
refs = cat.acoustic_references.to_numpy(str)
require(all(refs), 'acoustic references')
L = len(cat)
ii, jj = np.triu_indices(L, 1)
DW = ((traits[:,None,:2]-traits[None,:,:2])**2).sum(2)
DA = ((traits[:,None,2:]-traits[None,:,2:])**2).sum(2)
DIST = np.column_stack([DW[ii,jj], DA[ii,jj]])
env = csv(V['forest_environment_original.csv.gz'], True).sort_values('parent_id').reset_index(drop=True)
require(len(env) == 3774 and env.parent_id.is_unique, 'forest census')
ids = env.parent_id.to_numpy(int)
require(np.array_equal(ids, env.row*360+env.col), 'native parent keys')
M = M0[ix][:,ids].T.astype(float)
n = M.sum(1)
richness = M0[:,ids].sum(0)
close('forest original mapped richness', richness, env.richness)
coverage = np.divide(n, richness, out=np.full(len(n),np.nan), where=richness>0)
old_support = csv(T['all_native_support.csv.gz'], True).set_index('parent_id').loc[ids]
close('B60A matched richness', n, old_support.matched_taxa)
close('B60A matched coverage', coverage, old_support.matched_fraction)
env['matched_taxa'] = n.astype(int)
env['matched_fraction'] = coverage
env['log_matched_richness'] = np.log(np.maximum(n,1))
env['range_window'] = old_support.range_window.to_numpy()
mismatch = env.loc[env.region != env.range_window, ['parent_id','region','range_window']].to_dict('records')
require(len(mismatch) == 2, 'known forest/range-window assignment difference')

def build_arm(cutoff, grid):
    info, accepted, design = {}, [], {}
    keep = (n >= 5) & (coverage >= cutoff)
    for region in sorted(env.region.unique()):
        ind = np.flatnonzero(keep & env.region.eq(region).to_numpy())
        d = env.iloc[ind]
        b5, b10 = len(np.unique(spatial.blocks(d,5))), len(np.unique(spatial.blocks(d,10)))
        q = {'candidate_cells':len(d), 'blocks5':b5, 'blocks10':b10, 'status':'SUPPORT_STOP'}
        if len(d) >= 100 and b5 >= 10 and b10 >= 8:
            w = spatial.weights(d,grid)
            model = spatial.prepare_design(d,COLS,w)
            q.update(model['info'])
            q['status'] = model['status']
            if model['status'] == 'COMPUTED':
                accepted.extend(ind.tolist())
                design[region] = model
        else:
            q['reason'] = 'regional cell/block support'
        info[region] = q
    ind = np.array(accepted, dtype=int)
    d = env.iloc[ind].reset_index(drop=True)
    active = M[ind].any(0) if len(ind) else np.zeros(L,bool)
    regions = sorted(design)
    plan = {'cells':len(ind),'active_taxa':int(active.sum()),'regions':regions,'grid_weight':grid,
            'coverage_cutoff':cutoff,'region_support':info,
            'identity_sha256':sha(d[['parent_id','region']].to_csv(index=False).encode()),
            'parent_ids':d.parent_id.astype(int).tolist(), 'active_species':names[active].tolist()}
    return {'data':d,'idx':ind,'active':active,'plan':plan,'grid':grid,'design':design}

arms = {tag:build_arm(cut,grid) for tag,cut,grid in
        [('primary',.25,5),('weight8',.25,8),('coverage50',.5,5),('low_coverage',0.,5)]}
require(arms['primary']['plan']['cells'] == 638 and arms['primary']['plan']['regions'] == ['Europe','North_America'], 'frozen primary support')
plans = {k:v['plan'] for k,v in arms.items()}
support = {'stage':'B60B support only','source_receipts':RECEIPTS,'forest_region_mismatches':mismatch,'arms':plans}
if MODE == 'prepare':
    save(OUT/'support_plan.json',support)
    emit('B60B_SUPPORT', {k:{a:b for a,b in v.items() if a not in ['parent_ids','active_species']} for k,v in plans.items()})
    sys.exit(0)
require(MODE == 'score', 'prepare or score')
require((OUT/'support_plan.json').is_file() and json.loads((OUT/'support_plan.json').read_text()) == support, 'exact previously prepared support')

def groups(active, byref=False):
    labels = [(block_keys[i],refs[i]) if byref else block_keys[i] for i in range(L)]
    return [np.array([i for i in range(L) if active[i] and labels[i] == key],int)
            for key in sorted(set(labels)) if any(active[i] and labels[i] == key for i in range(L))]

def expectation(gs):
    labels = np.full(L,-1,int)
    for k,g in enumerate(gs):
        labels[g] = k
    out = np.zeros((len(ii),2))
    for a,b in itertools.combinations_with_replacement(range(len(gs)),2):
        ga,gb = gs[a],gs[b]
        mask = ((labels[ii] == a) & (labels[jj] == b)) | ((labels[ii] == b) & (labels[jj] == a))
        for j,D in enumerate([DW,DA]):
            q = D[np.ix_(ga,gb)]
            mean = q.sum()/(len(ga)*(len(ga)-1)) if a == b and len(ga)>1 else q.mean() if a != b else 0.
            out[mask,j] = mean
    return out

def evaluate(arm):
    d, ind = arm['data'].copy(), arm['idx']
    if not len(d):
        return {'status':'SUPPORT_STOP'}, None
    count = n[ind]
    B = M[ind][:,ii]*M[ind][:,jj]/(count*(count-1))[:,None]
    close('distinct-pair per-axis mass', B.sum(1), np.full(len(B),.5))
    P = M[ind]/count[:,None]
    observed = B@DIST
    for j,zz in enumerate([traits[:,:2],traits[:,2:]]):
        moments = (P@(zz*zz).sum(1)-((P@zz)**2).sum(1))/(1-1/count)
        close('independent moment disparity '+str(j),observed[:,j],moments)
    gs = groups(arm['active'])
    E = expectation(gs)
    expected = B@E
    residual = observed-expected
    components = np.column_stack([observed,expected,residual,residual[:,1]-residual[:,0]])
    labels = ['observed_wing','observed_acoustic','expected_wing','expected_acoustic','excess_wing','excess_acoustic','contrast']
    regions, fits, coefficients = {}, {}, []
    wtotal = np.zeros(len(d))
    for region in arm['plan']['regions']:
        sel = d.region.eq(region).to_numpy()
        f = d.loc[sel].reset_index(drop=True)
        w = spatial.weights(f,arm['grid'])
        wtotal[sel] = w/len(arm['plan']['regions'])
        model = arm['design'][region]
        beta = spatial.fit(model,components[sel],w)
        h = spatial.influence(model,w)
        pos = model['names'].index('within_entropy')
        close('FWL and full model slopes',h@components[sel],beta[pos],tol=1e-8)
        c = h@B[sel]
        pairbeta = np.r_[c@DIST,c@E,c@(DIST-E),(c@(DIST-E))[1]-(c@(DIST-E))[0]]
        close('cell and pair influence slopes',h@components[sel],pairbeta,tol=1e-8)
        slopes = dict(zip(labels,map(float,beta[pos])))
        close('domain difference slope',[slopes['contrast']],[slopes['excess_acoustic']-slopes['excess_wing']])
        regions[region] = {'data':f,'design':model,'w':w,'residual':residual[sel]}
        fits[region] = {'cells':len(f),'blocks10':len(np.unique(spatial.blocks(f,10))),
                        'coverage':float(w@f.matched_fraction),'slopes':slopes,
                        'means':dict(zip(labels,map(float,w@components[sel]))),'design':model['info']}
        coefficients.append(c)
    C = np.array(coefficients)
    mean_slopes = {k:float(np.mean([v['slopes'][k] for v in fits.values()])) for k in labels}
    close('geographic weights',wtotal.sum(),1.)
    for j,key in enumerate(labels):
        d[key] = components[:,j]
    d['weight'] = wtotal
    d['block5'] = spatial.blocks(d,5)
    d['block10'] = spatial.blocks(d,10)
    summary = {'status':'DESCRIPTIVE','regions':fits,'mean_slopes':mean_slopes,
               'weighted_coverage':float(wtotal@d.matched_fraction),'pair_count':int((B.sum(0)>0).sum()),
               'broad_geographic_support':len(fits)>=4}
    runtime = {'data':d,'B':B,'P':P,'regions':regions,'C':C,'E':E,'groups':gs,'active':arm['active'],
               'observed':observed,'expected':expected,'residual':residual,'weights':wtotal}
    return summary,runtime

def randomization(runtime, byref=False):
    C,E = runtime['C'],runtime['E']
    c = C.mean(0)
    nz = np.abs(c)>1e-14
    involved = np.zeros(L,bool)
    involved[ii[nz]] = True
    involved[jj[nz]] = True
    gs = groups(runtime['active'],byref)
    movable = [g for g in gs if len(g)>1 and len(np.unique(traits[g],axis=0))>1 and involved[g].any()]
    fine = expectation(gs)
    exact = float(c@((fine[:,1]-fine[:,0])-(E[:,1]-E[:,0])))
    if not byref:
        close('primary analytic null expectation',exact,0.)
    observed = float(c@((DIST[:,1]-DIST[:,0])-(E[:,1]-E[:,0])))
    out = {'status':'SUPPORT_STOP','p_two_sided':None,'movable_blocks':len(movable),
           'movable_taxa':sum(map(len,movable)),'nonzero_pair_coefficients':int(nz.sum()),
           'observed':observed,'exact_expected_statistic':exact,'reference_restricted':byref}
    if not (len(movable)>=4 and out['movable_taxa']>=20 and nz.sum()>=30):
        return out
    rng = np.random.default_rng([20261206,60,3 if byref else 2])
    perm = np.tile(np.arange(L),(N,1))
    for g in gs:
        if len(g)>1:
            perm[:,g] = np.array([rng.permutation(g) for _ in range(N)])
    drW = DW[perm[:,ii],perm[:,jj]]@C.T-E[:,0]@C.T
    drA = DA[perm[:,ii],perm[:,jj]]@C.T-E[:,1]@C.T
    values = (drA-drW).mean(1)
    distinct = len(np.unique(np.round(values,12)))
    sd = float(values.std())
    valid = distinct>=20 and sd>1e-12
    extreme = int(np.sum(abs(values-exact)>=abs(observed-exact)-1e-12))
    out.update(status='COMPUTED' if valid else 'SUPPORT_STOP',draws=N,distinct_statistics=distinct,
               null_mean=float(values.mean()),null_sd=sd,null_interval=np.quantile(values,[.025,.975]).tolist(),
               extreme_draws=extreme,p_two_sided=(1+extreme)/(N+1) if valid else None)
    data = {'draw':np.arange(N),'mean_wing':drW.mean(1),'mean_acoustic':drA.mean(1),'mean_contrast':values}
    for j,region in enumerate(runtime['regions']):
        data[region+'_wing'] = drW[:,j]
        data[region+'_acoustic'] = drA[:,j]
        data[region+'_contrast'] = drA[:,j]-drW[:,j]
    pd.DataFrame(data).to_csv(OUT/('reference_null.csv' if byref else 'primary_null.csv'),index=False)
    # Actual shuffled first draw: replay cell endpoints and regress directly.
    shuffled = np.column_stack([DW[perm[0,ii],perm[0,jj]],DA[perm[0,ii],perm[0,jj]]])
    y = runtime['B']@(shuffled-E)
    for j,(region,obj) in enumerate(runtime['regions'].items()):
        sel = runtime['data'].region.eq(region).to_numpy()
        b = spatial.fit(obj['design'],y[sel],obj['w'])[obj['design']['names'].index('within_entropy')]
        close('direct shuffled cell fit',b,[drW[0,j],drA[0,j]],tol=1e-8)
    return out

result = {'stage':'B60B measured matched disparity and forest structure','height_calibrated':False,
          'same_source_exploratory':True,'protocol':'STAGE_B60B_MATCHED_DISPARITY_FOREST_PROTOCOL.md',
          'source_receipts':RECEIPTS,'forest_region_mismatches':mismatch,'support':plans,'arms':{}}
main = None
for tag,arm in arms.items():
    summary,runtime = evaluate(arm)
    result['arms'][tag] = summary
    if runtime is None:
        continue
    runtime['data'].to_csv(OUT/(tag+'_cells.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
    emit('B60B_ARM',{'arm':tag,'cells':len(runtime['data']),'active_taxa':int(runtime['active'].sum()),
                     'mean_slopes':summary['mean_slopes'],'regions':{k:v['slopes'] for k,v in summary['regions'].items()}})
    if tag == 'primary':
        main = runtime
        old = csv(T['primary_cell_joint_FD.csv.gz'],True).set_index('parent_id').loc[main['data'].parent_id]
        close('B60A primary wing Q',2*(1-1/main['data'].matched_taxa.to_numpy())*main['observed'][:,0],old.wing_Q)
        close('B60A primary acoustic Q',2*(1-1/main['data'].matched_taxa.to_numpy())*main['observed'][:,1],old.sensory_Q)
        summary['null'] = randomization(main)
        summary['reference_null'] = randomization(main,True)
        emit('B60B_NULL',{'primary':summary['null'],'reference':summary['reference_null']})
        boot,draws = spatial.spatial_bootstrap(main['regions'],n=N,seed=(20261206,60,4))
        summary['bootstrap'] = boot
        draws.to_csv(OUT/'primary_bootstrap.csv',index=False)
        cv,folds,predictions = spatial.spatial_cv(main['regions'])
        summary['spatial_cv'] = cv
        folds.to_csv(OUT/'primary_spatial_folds.csv',index=False)
        predictions.to_csv(OUT/'primary_held_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
        emit('B60B_SPATIAL',{'bootstrap':boot,'cv':cv})

require(main is not None,'primary endpoint available')
primary = result['arms']['primary']
# Bootstrap and CV APIs expose the interval and screen explicitly.
interval = primary['bootstrap'].get('mean_contrast_interval')
direction = np.sign(primary['mean_slopes']['contrast'])
same_direction = direction != 0 and all(np.sign(v['slopes']['contrast']) == direction for v in primary['regions'].values())
association = (primary['null']['p_two_sided'] is not None and primary['null']['p_two_sided']<=.05
               and interval is not None and interval[0]*interval[1]>0
               and np.sign(interval[0]) == direction and same_direction)
result['decision'] = {'limited_region_association_screen':bool(association),
                      'broad_geographic_support':len(primary['regions'])>=4,
                      'all_regional_directions_agree':bool(same_direction),
                      'spatial_increment_screen':bool(primary['spatial_cv'].get('screen_pass',False)),
                      'height_use_kernel_supported':False}
mass = main['weights']@main['B']
use = mass>0
pair = pd.DataFrame({'species_a':names[ii[use]],'species_b':names[jj[use]],
                     'family_a':cat.family.to_numpy()[ii[use]],'family_b':cat.family.to_numpy()[jj[use]],
                     'profile_a':cat.coarse_profile.to_numpy()[ii[use]],'profile_b':cat.coarse_profile.to_numpy()[jj[use]],
                     'mean_pair_axis_weight':mass[use],'wing_distance':DIST[use,0],'acoustic_distance':DIST[use,1],
                     'expected_wing_distance':main['E'][use,0],'expected_acoustic_distance':main['E'][use,1],
                     'mean_slope_coefficient':main['C'].mean(0)[use]})
for j,region in enumerate(main['regions']):
    pair[region+'_slope_coefficient'] = main['C'][j,use]
pair.to_csv(OUT/'primary_pair_influences.csv',index=False)
cat = cat.rename(columns={'active_primary':'active_B60A_primary'})
cat['active_B60B_primary'] = main['active']
cat.to_csv(OUT/'joint_trait_source_catalogue.csv',index=False)

import rasterio
from affine import Affine
bands = ['observed_wing','observed_acoustic','expected_wing','expected_acoustic','excess_wing','excess_acoustic','contrast','within_entropy']
grid = np.full((len(bands),51120),-9999.,np.float32)
for j,key in enumerate(bands):
    values = main['data'][key].to_numpy(float)
    require(np.isfinite(values).all(),'raster endpoint finite')
    grid[j,main['data'].parent_id.to_numpy(int)] = values.astype(np.float32)
grid = grid.reshape(len(bands),142,360)
file = OUT/'matched_forest_disparity.tif'
with rasterio.open(file,'w',driver='GTiff',width=360,height=142,count=len(bands),dtype='float32',
                   crs='EPSG:6933',transform=Affine(*tr),nodata=-9999.,compress='deflate') as dst:
    dst.write(grid)
    dst.update_tags(scope='Measured matched-range disparity associated with measured forest structure; no bat height or occupancy forecast')
    for j,key in enumerate(bands,1):
        dst.set_band_description(j,key)
with rasterio.open(file) as src:
    require(np.array_equal(src.read(),grid) and src.descriptions == tuple(bands)
            and src.crs.to_epsg() == 6933 and src.transform == Affine(*tr), 'exact raster readback')
result['raster'] = {'sha256':sha(file.read_bytes()),'bands':bands,'finite_pixels':(grid!=-9999).sum((1,2)).tolist()}
result['audit'] = AUDIT
result['limits'] = 'Potential mapped assemblage of measured subset; family/profile label exchangeability, not branch-length adjustment. Two primary regions only; heterogeneous acoustic provenance. No local coexistence, resource overlap, causal filtering, or calibrated height interpretation.'
save(OUT/'result.json',result)
emit('B60B_DECISION',result['decision'])
emit('B60B_AUDIT',{'numerical':AUDIT,'raster':result['raster']})
print('B60B_DONE',flush=True)
