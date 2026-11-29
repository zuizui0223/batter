"""Outcome-blind cross-domain overlap checks; export aggregate support only."""
import json
import math

import numpy as np
import pandas as pd

from prepare import HERE, UPSTREAM, load_data, reconstruct


def group_frame(d):
    gi=np.arange(d['ng'])
    _,first=np.unique(d['gi'],return_index=True)
    return pd.DataFrame({'group':gi, 'source':d['sources'], 'year':d['years'],
        'sa':d['sa'][first],'sb':d['sb'][first], 'n':np.bincount(d['gi']),
        'block':[tuple(d['block_keys'][i]) for i in d['gb']]}, index=gi)


def summarize(d,groups,mask):
    g=groups.loc[mask]
    sel=mask[d['gi']]
    ep=np.unique(np.concatenate([d['ca'][sel],d['cb'][sel]]))
    return dict(comparisons=int(sel.sum()), groups=len(g), sources=g.source.nunique(),
        source_years=len(g[['source','year']].drop_duplicates()), blocks=g.block.nunique(),
        taxa=len(set(g.sa)|set(g.sb)), direct_species_pairs=len(g[['sa','sb']].drop_duplicates()),
        endpoint_cells=len(ep))


def lat_checks():
    # EPSG:6933 uses the WGS84 ellipsoidal cylindrical equal-area projection,
    # standard parallel 30 degrees. Here just compute the projected y of 51.6 N.
    eccentricity_squared=(2-1/298.257223563)/298.257223563
    e=math.sqrt(eccentricity_squared)
    sinlat=math.sin(math.radians(51.6))
    q=(1-e**2)*(sinlat/(1-e**2*sinlat**2)-math.log((1-e*sinlat)/(1+e*sinlat))/(2*e))
    k=math.cos(math.radians(30))/math.sqrt(1-e**2*.5**2)
    threshold=6378137*q/(2*k)/1000
    cols=['cell_y','training_latitude_support','north_extrapolation','latitude_boundary_cell']
    df=pd.read_csv(UPSTREAM/'fixed_environment/all_bat_species_cell_source_year_environment.csv.gz',usecols=cols)
    assert (df.training_latitude_support==(df.cell_y+1<=threshold)).all()
    assert (df.north_extrapolation==(df.cell_y>=threshold)).all()
    assert (df.latitude_boundary_cell==(df.cell_y==int(np.floor(threshold)))).all()
    return threshold


def run():
    threshold=lat_checks()
    a,b,roster,features=load_data()
    _,reference,frames,_,_,metadata=reconstruct()
    comparison={}
    for name,d,region in zip(['S','N'],(a,b),frames):
        old=reference(region)
        errors={key:float(np.max(np.abs(old[key]-d[key]))) for key in ['z','raw','gb','block']}
        assert not any(errors.values()) and old['sources']==d['sources']
        comparison[name]=errors
    ds=[a,b]
    names=['S','N']
    groups=[group_frame(d) for d in ds]
    summaries={}
    overlap=[]
    source_details=[]
    species_details=[]
    common_keys={
        'all':[],'shared_source':['source'],'shared_source_year':['source','year'],
        'shared_source_pair':['source','sa','sb'],
        'shared_source_year_pair':['source','year','sa','sb'],
        'shared_source_year_block_pair':['source','year','block','sa','sb']}
    for tag,cols in common_keys.items():
        keys=[[tuple(t) for t in g[cols].itertuples(index=False,name=None)] if cols else [()] * len(g) for g in groups]
        identical=set(keys[0]) & set(keys[1])
        mm=[np.array([t in identical for t in k]) for k in keys]
        subset=[g[m] for g,m in zip(groups,mm)]
        pr=sorted(set.intersection(*[set(g.source) for g in subset]))
        ablocks=[set(g.block) for g in subset]
        summaries[tag]={'matched_keys':len(identical) if cols else None,
            'shared_200km_blocks':len(ablocks[0]&ablocks[1]),
            'union_200km_blocks':len(ablocks[0]|ablocks[1]),
            **{nm:summarize(d,g,m) for nm,d,g,m in zip(names,ds,groups,mm)}}
        if tag=='shared_source_year_pair':
            for source_i,src in enumerate(pr,1):
                sg=[g[g.source.eq(src)] for g in subset]
                source_details.append({'source_index':source_i,
                                      **{f'{r}_{stat}':v for r,g in zip(names,sg)
                                         for stat,v in [('pairs',int(g.n.sum())),('blocks',g.block.nunique()),('taxa',len(set(g.sa)|set(g.sb))),('matched_year_pairs',len(g[['year','sa','sb']].drop_duplicates()))]}})
            for i,s in roster.iterrows():
                sg=[g[(g.sa==i)|(g.sb==i)] for g in subset]
                vals={'species':s.species,'sources_with_direct_matched_comparisons':len(set(sg[0].source)&set(sg[1].source))}
                for r,g in zip(names,sg):
                    vals[r+'_comparisons']=int(g.n.sum()); vals[r+'_blocks']=g.block.nunique()
                species_details.append(vals)
        for k,s in enumerate(names):
            rec={'design':tag,'region':s,**summaries[tag][s],'geographical_blocks_in_both_regions':summaries[tag]['shared_200km_blocks']}
            overlap.append(rec)
    manifest={'historical_code_blob_sha1':metadata['sha_source'],'snapshot_doi':'10.15468/dl.8yrbe7',
        'date_from':'2019-04-17','date_to':'2023-03-16','features':features,'sha256_inputs':metadata['pins'],
        'roster_reference':'context10/inputs/points.csv','roster':roster.species.tolist(),
        'seed_within_each_region':20261125,'cap_per_group':128,
        'latitude_threshold_N':51.6,'EPSG6933_threshold_y_km':threshold,'checked_all_latitude_flags':True,
        'boundary_rows_eligible_otherwise':metadata['excluded_boundary_rows'],'boundary_screened_records_eligible_otherwise':metadata['excluded_boundary_records'],
        'pair_array_replay_max_abs_difference':comparison,
        'records_before_pairing':{r:{'eligible_rows':len(f),'screened_records':int(f.screened_records.sum()),
                                   'unique_1km_cells':len(f[['cell_x','cell_y']].drop_duplicates())} for r,f in zip(names,frames)},
        'support':summaries}
    (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
    pd.DataFrame(overlap).to_csv(HERE/'support.csv',index=False)
    pd.DataFrame(source_details).to_csv(HERE/'shared_source_support.csv',index=False)
    pd.DataFrame(species_details).to_csv(HERE/'species_support.csv',index=False)
    print(pd.DataFrame(overlap).to_string(index=False))


if __name__=='__main__':
    run()
