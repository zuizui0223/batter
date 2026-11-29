"""Apply the fixed V32 latitude controls to the prior coarse BatAMP sample."""
import collections
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from run import survey, v32, read_ranges, wing, acquire, mapping

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(Path("latitude_ref/prospective/macro_community_fd/v32_latitude").resolve()))
import latitude_control as latmod

def summarize(values):
    omit=(values.sum()-values)/(len(values)-1)
    return {"mean_absolute_gain":float(values.mean()),"positive_blocks":int((values>1e-12).sum()),
            "zero_blocks":int((abs(values)<=1e-12).sum()),"negative_blocks":int((values < -1e-12).sum()),
            "min_omit_one":float(omit.min()),"max_omit_one":float(omit.max())}

def main():
    prior=json.loads((BASE/'observed_coarse_secondary.json').read_text())
    path=Path('components_ref/prospective/macro_community_fd/v32_strategy_components/primary_cells.npz')
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='e2f5a36d52a7b6a8bb317de692b8bf5b40ad8910b05167fdfaa9e817c89b721c'
    a=np.load(path,allow_pickle=False);rc=a['rc'].astype(np.int64);reg=a['reg'].astype(str)
    y=a['Y_raw'];x=a['X'];lat=np.abs(a['lat'].reshape(-1,1));scale=float(a['scale'].item())
    b=np.unique(rc//10,axis=0,return_inverse=True)[1];target=reg=='North_America';bt=b[target]
    tr=~target&~np.isin(b,bt);f=latmod.native_block_folds(rc[target],10);yt=y[target]
    preds={}
    for name,z,ties in [('T',None,False),('C',x,False),('L',lat,True),('CL',np.c_[x,lat],False)]:
        pr=latmod.source_analog(z,y,reg,b,tr,target,ties) if z is not None else None
        est=np.empty_like(yt)
        for k in range(5):
            test=f==k;cal=f==(k+1)%5; wt=latmod.balanced_weights(np.zeros(cal.sum()),bt[cal])
            mean=wt@yt[cal]
            est[test]=mean if pr is None else latmod.project_simplex(pr[test]+mean-wt@pr[cal])
        preds[name]=est
    target_weights=latmod.balanced_weights(np.zeros(sum(target)),bt)
    pinned={'T':0.1438622840151916,'C':0.08354776107474195,'L':0.07778708850207103,'CL':0.07856100875054754}
    mapped_replay={k:float(target_weights@np.sum(((v-yt)/scale)**2,axis=1)) for k,v in preds.items()}
    assert all(abs(mapped_replay[k]-v)<1e-9 for k,v in pinned.items())

    receipt={}; names,R,shape,crs,T=read_ranges(receipt)
    w=wing(receipt);reported,sources,_=acquire(receipt)
    broad=mapping(reported,sources,names,w,receipt).sort_index()
    tab=broad.loc[broad.index.intersection(w.index)].sort_index()
    nrc=rc[target];native=np.ravel_multi_index(nrc.T,shape)
    rr=R[[names.index(n) for n in tab.index]][:,native].T
    z,replay_scale=v32.encode(tab,w,True);J=z[:,:12]*replay_scale
    assert np.isclose(scale,replay_scale) and np.allclose(yt,(rr@J)/rr.sum(1,keepdims=True))
    roster={c:np.flatnonzero(row) for c,row in zip(native,rr)}
    units=survey(receipt,tab.index,J,native,roster,shape,crs,T)
    for key in ['flow','empty_units','detected_species','monitored_species','detected_profiles','monitored_profiles']:
        assert receipt[key]==prior[key],key
    by_cell=collections.defaultdict(list)
    for (cell,site),g in units.groupby(['cell','site']):
        by_cell[cell].append([np.mean([J[species].mean(0) for species in s],axis=0) for s in [g.seen,g.menu]])
    cells=sorted(by_cell);ix=pd.Index(native).get_indexer(cells);assert min(ix)>=0
    block=bt[ix];unique=np.unique(block);fold_counts=np.bincount(f[ix],minlength=5).tolist()
    assert (len(units),sum(len(x) for x in by_cell.values()),len(cells),len(unique))==(294,203,69,13)
    assert fold_counts==[17,7,16,23,6]
    obs=np.array([np.mean(by_cell[c],axis=0) for c in cells])
    out={'status':'POSTHOC_FIELD_GEOGRAPHY_CONTROL_SCORED','support':receipt['flow']['nonempty'],'blocks':len(unique),
         'fold_counts':fold_counts,'North_America_map_MSE_replay':mapped_replay,'scores':{}}
    paired={}
    for label,truth in [('detected',obs[:,0,:]),('monitored',obs[:,1,:]),('mapped',yt[ix])]:
        loss={}
        for model,est in preds.items():
            sq=np.sum(((est[ix]-truth)/scale)**2,axis=1)
            loss[model]=np.array([sq[block==v].mean() for v in unique])
        mse={k:float(v.mean()) for k,v in loss.items()}
        assert abs(mse['T']-prior['scores'][label]['MSE']['T'])<1e-9
        assert abs(mse['C']-prior['scores'][label]['MSE']['A'])<1e-9
        stats={}
        for k,ref in [('C','L'),('CL','L'),('L','T')]:
            name=k+'_vs_'+ref
            gain=loss[ref]-loss[k];paired[label,name]=gain
            stats[name]={'percent_lower_MSE':float(100*gain.mean()/mse[ref]),**summarize(gain)}
        out['scores'][label]={'MSE':mse,'comparisons':stats}
    out['detected_minus_menu_gain']={k:summarize(paired['detected',k]-paired['monitored',k]) for k in stats}
    Path('observed_geography.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    main()
