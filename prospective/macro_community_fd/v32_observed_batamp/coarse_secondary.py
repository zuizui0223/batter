"""Fixed coarse-grain secondary score after the two-grain support stop."""
import collections
import json
from pathlib import Path
import numpy as np
import pandas as pd
from run import maps, survey
from macro_fd_v32_regional_pool_transfer import STRATA, COARSE

def main():
    out={}
    names,J,scale,native,roster,shape,crs,T,pred=maps(out)
    units=survey(out,names,J,native,roster,shape,crs,T)
    prior=json.loads(Path(__file__).with_name("observed_result.json").read_text())
    assert prior['status']=='OBSERVATION_SUPPORT_STOP'
    assert all(v for k,v in prior['gates'].items() if k!='folds_5') and not prior['gates']['folds_5']
    for key in ['flow','empty_units','detected_species','monitored_species','detected_profiles','monitored_profiles']:
        assert prior[key]==out[key],key
    p=pred[10]
    site_by_cell=collections.defaultdict(list)
    for (cell,site),g in units.groupby(['cell','site']):
        averages=[np.mean([J[species].mean(0) for species in rows],axis=0) for rows in [g.seen,g.menu]]
        site_by_cell[cell].append(averages)
    cells=sorted(site_by_cell)
    ix=pd.Index(native).get_indexer(cells); assert min(ix)>=0
    observed=np.array([np.mean(site_by_cell[c],axis=0) for c in cells])
    block=p['block'][ix]; unique=np.unique(block)
    fold_counts=np.bincount(p['fold'][ix],minlength=5).tolist()
    assert (len(units),sum(len(x) for x in site_by_cell.values()),len(cells),len(unique))==(294,203,69,13)
    assert fold_counts==[17,7,16,23,6]
    gains={}
    out['blocks']=len(unique);out['fold_counts']=fold_counts;out['scores']={};out['profiles']={}
    labels=[d+"_"+s for d in COARSE for s in STRATA]
    def summarize(g):
        return dict(mean=float(g.mean()),positive_blocks=int((g>0).sum()),
                    zero_blocks=int((g==0).sum()),min_omit_one=float(((g.sum()-g)/(len(g)-1)).min()),
                    max_omit_one=float(((g.sum()-g)/(len(g)-1)).max()))
    for name,composition in [('detected',observed[:,0,:]),('monitored',observed[:,1,:]),('mapped',p['map'][ix])]:
        losses={}
        for model in ['T','A']:
            sq=np.square((p[model][ix]-composition)/scale).sum(axis=1)
            losses[model]=np.array([sq[block==b].mean() for b in unique])
        g=losses['T']-losses['A']; gains[name]=g
        avg={k:float(v.mean()) for k,v in losses.items()}
        out['scores'][name]=dict(MSE=avg,relative_gain=float(g.mean()/avg['T']),gain=summarize(g))
        avg_profiles=np.mean([composition[block==b].mean(0) for b in unique],axis=0)
        assert np.isclose(avg_profiles.sum(),1)
        out['profiles'][name]=dict(zip(labels,avg_profiles.tolist()))
    out['detected_minus_menu_gain']=summarize(gains['detected']-gains['monitored'])
    out['status']='SUPPORTED_GRAIN_SECONDARY_SCORED';out['original_two_grain_status']=prior['status']
    Path('observed_coarse_secondary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
