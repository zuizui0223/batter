"""Exact method/basis label support and marginal R50 endpoint ranks."""
import gzip
import itertools
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'input'))
from prepare import reconstruct


def add_grid(records):
    coords=records[['lon','lat']].drop_duplicates()
    try:
        from pyproj import Transformer
        T=Transformer.from_crs(4326,6933,always_xy=True)
        x,y=T.transform(coords.lon.to_numpy(),coords.lat.to_numpy())
    except ImportError:
        data=''.join(f'{x:.17g} {y:.17g}\n' for x,y in coords.itertuples(index=False,name=None))
        output=subprocess.run(['gdaltransform','-s_srs','EPSG:4326','-t_srs','EPSG:6933'],input=data,
                              text=True,capture_output=True,check=True).stdout
        x,y=np.fromstring(output,sep=' ').reshape(-1,3)[:,:2].T
    coords=coords.copy()
    coords['cell_x']=np.floor(x/1000).astype(int)
    coords['cell_y']=np.floor(y/1000).astype(int)
    return records.merge(coords,on=['lon','lat'],validate='m:1').drop(columns=['lon','lat'])


def rank_group(u,v):
    a,b=u.R50.to_numpy(),np.sort(v.R50.to_numpy())
    shared=len(set(u.cell) & set(v.cell))
    pairs=len(a)*len(b)-shared
    if pairs<=0:
        return None
    lo=np.searchsorted(b,a,side='left');hi=np.searchsorted(b,a,side='right')
    wins=(lo+hi).sum()/2-shared/2
    assert 0<=wins<=pairs
    return pairs,wins/pairs


def tabulate(frame,method,keys):
    grouping=['dataset_key','year',*keys]
    eligible=frame.loc[frame.protocol.ne('')] if 'protocol' in keys else frame
    pts=eligible[['region',*grouping,'bx','by','cell','key','R50']].drop_duplicates()
    records=[]
    for ids,v in pts.groupby(['region',*grouping,'bx','by'],sort=False):
        groups={key:f for key,f in v.groupby('key')}
        for s,t in itertools.combinations(sorted(groups),2):
            z=rank_group(groups[s],groups[t])
            if z is not None:
                records.append([*ids,s,t,*z])
    g=pd.DataFrame(records,columns=['region',*grouping,'bx','by','s','t','n','rank'])
    out={'match':method,'eligible_records_south':int((eligible.region=='south').sum()),'eligible_records_north':int((eligible.region=='north').sum())}
    if len(g)==0:
        return {**out,'shared_strata':0},[]
    levels=[*grouping,'s','t']
    sums=g.groupby([*levels,'region']).agg(uncapped=('n','sum'),rank=('rank','mean'),blocks=('rank','size')).unstack()
    matched=sums.dropna()
    paired=matched.reset_index()
    out['shared_strata']=len(paired)
    if not len(paired):
        return out,[]
    sub=pd.DataFrame({k:paired[k].to_numpy().ravel() for k in levels})
    for side in ['south','north']:
        sub[side]=matched['rank',side].to_numpy()
        sub[side+'_n']=matched['uncapped',side].to_numpy().astype(int)
    p=sub.groupby(['dataset_key','s','t'])[['south','north']].mean()
    bypair=p.groupby(['s','t']).mean()
    bypair['n_providers']=p.groupby(['s','t']).size()
    bypair['difference']=bypair.north-bypair.south
    # Pair-specific orientation is fixed by the archived species-key ordering.
    out.update(providers=int(sub.dataset_key.nunique()),provider_years=int(len(sub[['dataset_key','year']].drop_duplicates())),
               taxon_pairs=len(bypair),species=len(set(sub.s)|set(sub.t)),
               taxon_pairs_with_multiple_sources=int((bypair.n_providers>=2).sum()),
               rank_change_rms_equal_pairs=float(np.sqrt(np.mean(bypair.difference**2))))
    if 'protocol' in keys:
        out['distinct_nonblank_normalized_protocols']=int(sub.protocol.nunique())
    if 'basis' in keys:
        out['shared_strata_by_basis']={str(k):int(i) for k,i in sub.basis.value_counts().items()}
    g=g.merge(sub[levels],on=levels,validate='m:1')
    for side in ['south','north']:
        v=g.loc[g.region==side]
        out[side+'_uncapped_cell_pairs']=int(v.n.sum())
        out[side+'_blocks']=int(len(v[['bx','by']].drop_duplicates()))
    return out,[dict(match=method,species_key_first=s,species_key_second=t,**row) for (s,t),row in bypair.to_dict('index').items()]


def load_screened_records():
    cols=['species','snapshot_species_key','dataset_key','year','license','lon','lat','basis','protocol','roost']
    with gzip.open(HERE/'raw/coded.jsonl.gz','rt') as f:
        records=pd.DataFrame((json.loads(line) for line in f),columns=cols)
    keys=['species','snapshot_species_key','cell_x','cell_y','dataset_key','year','license']
    records=add_grid(records)
    _,_,rows,_,_,_=reconstruct()
    eligible=pd.concat([d.assign(region=r) for r,d in zip(['south','north'],rows)],ignore_index=True)
    assert not eligible.duplicated(keys).any()
    joined=records.merge(eligible[[*keys,'region','bx','by','R50','species_key','records','flag_roost_context','screened_records']],on=keys,
                         validate='m:1').rename(columns={'species_key':'key'})
    check=joined.groupby(keys,dropna=False).agg(n=('key','size'),rm=('roost','sum')).reset_index().merge(eligible,on=keys,validate='1:1')
    assert len(check)==len(eligible) and check.n.eq(check.records).all() and check.rm.eq(check.flag_roost_context).all()
    joined=joined[joined.roost.eq(0)].copy()
    assert len(joined)==eligible.screened_records.sum()
    joined['cell']=list(zip(joined.cell_x,joined.cell_y))
    return joined,len(records),len(check)


def main():
    joined,raw_count,key_count=load_screened_records()
    summaries=[];pairs=[]
    for method,dimensions in [('provider_year_pair',[]),('plus_basis',['basis']),('plus_basis_documented_protocol',['basis','protocol'])]:
        a,b=tabulate(joined,method,dimensions)
        summaries.append(a);pairs.extend(b)
    assert summaries[0]['shared_strata']==332
    file=HERE/'support.json'
    file.write_text(json.dumps({'raw_records':raw_count,'verified_species_cell_provider_year_license_rows':key_count,'matching':summaries},
                              indent=2,allow_nan=False)+'\n')
    pd.DataFrame(pairs).to_csv(HERE/'rank_support.csv',index=False)
    print(file.read_text())


if __name__=='__main__':
    main()
