"""Exploratory exclusion of P. auritus and M. daubentonii before model fitting."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'inputs'))
import estimate

EXCLUDED = ('5218507','2432439')


def run(out, workers, excluded, omitted_names):
    models, frame = estimate.make_models(exclude=excluded)
    assert not set(excluded) & set(frame.species_key)
    estimate.MODELS = models
    estimate.CORE = np.arange(len(frame))
    report = {'omitted_species':list(omitted_names),
              'species':frame.species.to_list(),'ridge':estimate.network.RIDGE,'seed':estimate.network.SEED,
              'sampling':'original pair-generation and cap retained; every pair containing a deleted taxon is dropped before fitting; remaining network, group weights, EU endpoint scales and AR projector re-estimated; two region fits, common reduced-roster scales',
              'regions':{}}
    for model,rn in zip(models,estimate.REGIONS):
        grad = estimate.register(model,frame,rn)
        assert model.counts(np.ones(len(model.count),dtype=bool))==(len(frame),1)
        report['regions'][rn]={'pairs':len(model.group),'groups':len(model.count),'blocks':len(model.block_ids),
                'providers':len(model.provider_ids),'endpoint_cells':np.unique(np.r_[model.ca,model.cb]).size,
                'point_max_gradient':grad}
    h,basis=estimate.write_points(out,frame)
    print('POINTS READY', report['regions'],flush=True)
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context('fork')) as pool:
        for r,rn in enumerate(estimate.REGIONS):
            for scheme in estimate.SCHEMES:
                jobs=[(r,scheme,i) for i in range(999)]
                fits=list(pool.map(estimate.one_draw,jobs,chunksize=4))
                ix=[v[0] for v in fits]
                values=np.stack([v[4] for v in fits])
                valid=np.isfinite(values).all(axis=1)
                assert np.array_equal(valid, np.array([v[2] for v in fits])==1)
                stats=estimate.write_draws(out,frame,values,ix,rn,scheme,h,basis)
                report['regions'][rn][scheme]=stats
                (out/'run.json').write_text(json.dumps(report,indent=2)+'\n')
                print(rn,scheme,stats,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--out',type=Path,default=HERE)
    args = parser.parse_args()
    run(args.out, args.workers, EXCLUDED, ['Plecotus auritus','Myotis daubentonii'])
