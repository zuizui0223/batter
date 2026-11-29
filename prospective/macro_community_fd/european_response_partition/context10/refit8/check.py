"""Check the saved eight-taxon full-data responses with a dense design."""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

from refit import EXCLUDED, HERE
sys.path.insert(0,str(HERE.parents[1]/'north/fit'))
from network import input_data
from validate import dense, weights


def check(folder, excluded):
    source, traits = input_data()
    frame = pd.read_csv(folder/'points.csv',dtype={'species_key':str})
    assert frame.species_key.nunique() == 10-len(excluded)
    assert set(frame.species_key).isdisjoint(excluded)
    sd_reference = None
    output = {}
    for rn, data in [('europe',source['A']),('north',source['B'])]:
        ids = [source['ix'][k] for k in frame.species_key]
        use = np.isin(data['sa'],ids) & np.isin(data['sb'],ids)
        if sd_reference is None:
            endpoint = np.unique(np.r_[data['ca'][use],data['cb'][use]])
            sd_reference = data['raw'][endpoint].std(axis=0)
        ar = traits.loc[frame.species_key,'AR'].to_numpy(float)
        design = dense(data,ids,use,(ar-ar.mean())/ar.std(),sd_reference)
        weight = weights(data,use)
        def objective(params):
            linear = design@params
            return (weight@np.logaddexp(0,-linear)+.1*(params@params),
                    design.T@(-weight*expit(-linear))+.2*params)
        fit = minimize(objective,np.zeros(design.shape[1]),method='L-BFGS-B',jac=True,
                       options={'maxiter':400,'ftol':1e-12,'gtol':1e-7})
        assert fit.success
        direct = fit.x[-len(ids):]*.1/sd_reference[-1]
        maximum = float(np.max(np.abs(direct-frame[rn].to_numpy())))
        assert maximum < 1e-8
        output[rn] = {'pairs':int(use.sum()),'maximum_absolute_dense_slope_error':maximum}
    output['european_R50_scale_sd'] = float(sd_reference[-1])
    (folder/'validation.json').write_text(json.dumps(output,indent=2)+'\n')
    print(output)


if __name__ == '__main__':
    check(HERE, EXCLUDED)
