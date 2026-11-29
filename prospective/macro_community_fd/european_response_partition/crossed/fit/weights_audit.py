"""Validate matched weights via independent group aggregation, vary weighting on fixed rows."""
import json

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

from paired import HERE, construct, get_weights, load_data
from validate import dense


def run():
    a,b,roster,_=load_data()
    rows=[]; validation={}
    for year in [True,False]:
        tag='provider_pair_year' if year else 'provider_pair'
        ctx=construct(a,b,roster,year)
        ids=ctx['ids']
        base=get_weights(ctx,np.ones(ctx['n_providers']),np.ones(ctx['n_blocks']))
        by_scheme={k:[] for k in ['equal_provider_matched_strata','equal_matched_strata','equal_provider_only','original_block_group']}
        for idx,(d,m,gm,w,mask) in enumerate(zip([a,b],ctx['models'],ctx['maps'],base,ctx['masks'])):
            g=m.group
            df=pd.DataFrame({'g':g,'block':m.block,'provider':m.provider,'pairstratum':gm['group_pair'][g]})
            def n_by(keys,col):
                return df.groupby(keys)[col].transform('nunique').to_numpy()
            group_count=df.groupby('g').g.transform('size').to_numpy()
            paired_inside=1/(n_by(['pairstratum'],'block')*n_by(['pairstratum','block'],'g')*group_count)
            scheme_weights={'equal_provider_matched_strata':paired_inside/(ctx['n_providers']*n_by(['provider'],'pairstratum')),
                            'equal_matched_strata':paired_inside/df.pairstratum.nunique(),
                            'equal_provider_only':1/(ctx['n_providers']*n_by(['provider'],'block')*n_by(['provider','block'],'g')*group_count),
                            'original_block_group':1/(df.block.nunique()*n_by(['block'],'g')*group_count)}
            max_weight_error=np.max(abs(w-scheme_weights['equal_provider_matched_strata']))
            assert max_weight_error<1e-14
            for k,v in scheme_weights.items():
                slope=m.fit(v)[0]
                by_scheme[k].append(slope)
            direct=dense(d,ids,mask,m.az,ctx['sd'])
            def objective(params):
                h=direct@params
                return w@np.logaddexp(0,-h)+.1*(params@params),direct.T@(-w*expit(-h))+.2*params
            res=minimize(objective,np.zeros(direct.shape[1]),method='L-BFGS-B',jac=True,options={'ftol':1e-12,'gtol':1e-7})
            verify=np.max(abs(by_scheme['equal_provider_matched_strata'][-1]-res.x[-len(ids):]*m.rscale))
            assert res.success and verify<1e-7
            validation[f'{tag}_{idx}']={'weight_max_abs_error':float(max_weight_error),'slope_max_abs_error':float(verify)}
        for name,(s,n) in by_scheme.items():
            rows.append({'match':tag,'weights':name,'rms':np.sqrt(np.mean((n-s)**2)),
                         'squared_distance':np.sum((n-s)**2),'pearson':np.corrcoef(s,n)[0,1]})
    pd.DataFrame(rows).to_csv(HERE/'weight_sensitivity.csv',index=False)
    (HERE/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')


if __name__=='__main__':
    run()
