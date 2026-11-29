"""Recover whole-species R50 response vectors from the archived harmonized B2 fit.

Run from any directory with BLAS threads limited to one for multiprocessing.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import io
import json
from multiprocessing import get_context
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
NETWORK = HERE.parents[1] / 'north/fit'
sys.path.insert(0, str(NETWORK))
import network

REGIONS = ('europe', 'north')
SCHEMES = ('block', 'provider')


def make_models(exclude=()):
    source, traits = network.input_data()
    a, b = source['A'], source['B']
    old = [source['ix'][k] for k in source['roster']]
    north = np.isin(b['sa'], old) & np.isin(b['sb'], old)
    ids = np.unique(np.r_[b['sa'][north], b['sb'][north]]).tolist()
    assert len(ids) == 10 and np.count_nonzero(north) == 47741
    ids = [i for i in ids if source['taxa'][i] not in exclude]
    keys = [source['taxa'][i] for i in ids]
    if len(keys) != 10-len(exclude):
        raise ValueError('A requested deletion is outside the ten-species roster')
    north = np.isin(b['sa'], ids) & np.isin(b['sb'], ids)
    names = traits.loc[keys, 'species'].str.replace('_', ' ').to_list()
    eu = np.isin(a['sa'], ids) & np.isin(a['sb'], ids)
    cells = np.unique(np.r_[a['ca'][eu], a['cb'][eu]])
    sd = a['raw'][cells].std(axis=0)
    ar = traits.loc[keys, 'AR'].to_numpy(float)
    az = (ar - ar.mean()) / ar.std()
    models = [network.Model(a, ids, eu, az, sd), network.Model(b, ids, north, az, sd)]
    if not exclude:
        assert [len(m.group) for m in models]==[25849,47741]
    return models, pd.DataFrame({'species_key':keys,'species':names,'AR':ar})


def register(model, frame, region):
    full, model.full, grad = model.fit(model.weights('block', np.ones(len(model.block_ids))))
    frame[region] = full
    for kind, unit in [('providers',model.provider), ('blocks',model.block)]:
        frame[region+'_'+kind] = [np.unique(unit[(model.sa == i)|(model.sb == i)]).size for i in range(model.n)]
    frame[region+'_pairs'] = [int(((model.sa == i)|(model.sb == i)).sum()) for i in range(model.n)]
    return grad


def one_draw(task):
    r, scheme, i = task
    model = MODELS[r]
    provider = scheme == 'provider'
    groups = model.group_provider if provider else model.group_block
    n = len(model.provider_ids if provider else model.block_ids)
    rng = np.random.default_rng(np.random.SeedSequence([network.SEED,r,int(provider),i,1031]))
    multiplicity = np.bincount(rng.choice(n,size=n,replace=True),minlength=n)
    use = multiplicity[groups] > 0
    a, b = model.sa_group[use], model.sb_group[use]
    graph = csr_matrix((np.ones(len(a)),(a,b)), shape=(model.n,model.n))
    components, labels = connected_components(graph,directed=False)
    all_connected = components == 1
    core_connected = np.unique(labels[CORE]).size == 1
    full = np.full(model.n,np.nan)
    core = np.full(len(CORE),np.nan)
    grad = np.nan
    if core_connected:
        slopes, _, grad = model.fit(model.weights(scheme,multiplicity))
        core = slopes[CORE] - slopes[CORE].mean()
        if all_connected:
            full = slopes
    return i, len(np.unique(np.r_[a,b])), components, grad, full, core


def write_points(folder,frame):
    folder.mkdir(exist_ok=True,parents=True)
    frame.to_csv(folder/'points.csv',index=False)
    h = helmert(len(frame))
    basis = [f'h{i+1}' for i in range(len(frame)-1)]
    pd.DataFrame(h,index=basis,columns=frame.species).to_csv(folder/'helmert.csv',index_label='contrast')
    assert np.allclose(h @ h.T, np.eye(len(frame)-1))
    return h,basis


def write_draws(folder, frame, values, index, region, scheme, h, basis):
    d = pd.DataFrame(values,index=index,columns=frame.species)
    prefix = folder/f'{region}_{scheme}'
    d.to_csv(str(prefix)+'_draws.csv',index_label='draw')
    valid = d.dropna()
    a = valid.to_numpy()
    assert np.allclose(a.sum(axis=1),0,atol=1e-8)
    assert (d.isna().sum(axis=1).isin((0,len(frame)))).all()
    valid.cov().to_csv(str(prefix)+'_cov.csv',index_label='species')
    cov = np.cov(a @ h.T,rowvar=False)
    pd.DataFrame(cov,index=basis,columns=basis).to_csv(str(prefix)+'_helmert_cov.csv',index_label='contrast')
    return {'draws':len(d),'complete':len(valid),'max_abs_draw_sum':float(np.max(np.abs(a.sum(axis=1)))),
            'min_helmert_cov_eigenvalue':float(np.linalg.eigvalsh(cov).min())}


def reference_draws(region,scheme):
    name = f'{region}_{scheme}_draws.csv'
    with zipfile.ZipFile(NETWORK/'result/cluster_draws.zip') as z:
        return pd.read_csv(io.BytesIO(z.read(name))).set_index('draw')


def main(args):
    global MODELS, CORE
    MODELS, frame = make_models()
    point_grad = [register(m,frame,rn) for m,rn in zip(MODELS,REGIONS)]
    include = (frame[['europe_providers','north_providers']].min(axis=1).ge(2) &
               frame[['europe_blocks','north_blocks']].min(axis=1).ge(3))
    CORE = np.flatnonzero(include)
    assert 2 < len(CORE) < len(frame)
    frame['core'] = include
    core_frame = frame.loc[include].reset_index(drop=True).copy()
    core_frame[list(REGIONS)] -= core_frame[list(REGIONS)].mean()
    out = args.out.resolve()
    core_out = out/'core'
    h,basis = write_points(out,frame)
    hc,bc = write_points(core_out,core_frame)
    old = json.loads((NETWORK/'result/report.json').read_text())
    targets = old['eligible_targets']
    idx = [frame.index[frame.species.eq(t)][0] for t in targets]
    ref_idx = frame.index[frame.species_key.eq(network.REF)][0]
    report = {'scheme':'exact network.py B2 fit with independently seeded draws by region and cluster',
              'contrast_units':'relative change in recorded-label log odds per +0.1 R50',
              'ridge':network.RIDGE,'seed':network.SEED,'prior_model_file_sha256':sha256((NETWORK/'network.py').read_bytes()).hexdigest(),
              'reference_draw_zip_sha256':sha256((NETWORK/'result/cluster_draws.zip').read_bytes()).hexdigest(),
              'reference_region_scaling':old['scale_sd'],'feature_order': old['feature_order'],
              'core_rule':'taxon in >=2 providers and >=3 blocks per region in common ten-species network; same fitted ten-species model and nuisance parameterization, requiring core taxa in a connected component; recenter on core only',
              'point_max_abs_gradient':point_grad,'full_species':frame.species.to_list(),'core_species':core_frame.species.to_list(),
              'regions':{}}
    print('POINTS READY', frame.to_string(index=False),flush=True)
    for j,region in enumerate(REGIONS):
        dif = frame.loc[idx,region].to_numpy() - frame.loc[ref_idx,region]
        expected = [old[region]['contrasts'][t]['estimate'] for t in targets]
        assert np.allclose(dif,expected,rtol=0.,atol=1e-11)
        report['regions'][region] = {'point_max_abs_replay':float(np.abs(dif-expected).max())}
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context('fork')) as pool:
        for r,region in enumerate(REGIONS):
            for scheme in SCHEMES:
                jobs = [(r,scheme,i) for i in range(999)]
                result = list(pool.map(one_draw,jobs,chunksize=4))
                index = [row[0] for row in result]
                full = np.stack([row[4] for row in result])
                core = np.stack([row[5] for row in result])
                reference = reference_draws(region,scheme)
                candidate = full[:,idx] - full[:,ref_idx,None]
                assert np.array_equal(np.isnan(candidate),reference[targets].isna().to_numpy())
                max_error = float(np.nanmax(np.abs(candidate - reference[targets].to_numpy())))
                assert max_error < 1e-10, max_error
                assert np.array_equal(reference['components'],[row[2] for row in result])
                assert np.array_equal(reference['represented_taxa'],[row[1] for row in result])
                stat = write_draws(out,frame,full,index,region,scheme,h,basis)
                stat_core = write_draws(core_out,core_frame,core,index,region,scheme,hc,bc)
                report['regions'][region][scheme]={'reference_draw_max_abs_replay':max_error,'full':stat,'core':stat_core,
                                                  'all_fit_max_abs_gradient':float(np.nanmax([row[3] for row in result]))}
                (out/'replay.json').write_text(json.dumps(report,indent=2)+'\n')
                print(region,scheme,stat['complete'],stat_core['complete'],max_error,flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--out',type=Path,default=HERE)
    main(parser.parse_args())
