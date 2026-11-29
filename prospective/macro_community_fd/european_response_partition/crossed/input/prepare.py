"""Reconstruct paired observations from one fixed GBIF snapshot across 51.6°N.

The historical sampler is pinned and executed unchanged except for returning
year and globally comparable block labels for each retained matching stratum.
This module returns raw identifiers for in-memory matching only.
"""
import hashlib
import json
import os
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
UPSTREAM = ROOT / 'north/input'


@lru_cache(maxsize=1)
def reconstruct():
    path = UPSTREAM / 'src/fixed_northern_transfer_v1.py'
    pin = json.loads((UPSTREAM/'input_manifest.json').read_text())['source_files']
    expected = next(x['git_blob_sha1'] for x in pin if x['path'].endswith('/'+path.name))
    body = path.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(body)).encode()+b'\0'+body).hexdigest()==expected
    source = body.decode()
    prefix = source.split('def coverage(d):')[0]
    code = source.split('def pairs(d):')[1].split('A=pairs(train);')[0]
    assert source.count('def pairs(d):') == source.count('A=pairs(train);') == 1
    original = 'def pairs(d):'+code
    updated = original
    for old, new in [
        ('sources=[]', 'sources=[];years=[]'),
        ('sources.append(str(key[0]))', 'sources.append(str(key[0]));years.append(int(key[1]))'),
        ('"sources":sources', '"years":years,"block_keys":blocks,"sources":sources')]:
        assert updated.count(old)==1
        updated=updated.replace(old,new)

    saved = os.getcwd()
    ns={'__file__':str(path)}
    try:
        os.chdir(UPSTREAM)
        exec(compile(prefix,str(path),'exec'),ns)
    finally:
        os.chdir(saved)
    roster=pd.read_csv(ROOT/'context10/inputs/points.csv',dtype={'species_key':str})[['species_key','species','AR']].copy()
    assert len(roster)==10 and roster.species_key.is_unique and roster.species_key.tolist()==sorted(roster.species_key)
    ns['ix']={k:i for i,k in enumerate(roster.species_key)}
    exec(compile(original,str(path),'exec'),ns)
    reference=ns['pairs']
    exec(compile(updated,str(path),'exec'),ns)
    q=ns['q']
    boundary=ns['boolcol'](q,'latitude_boundary_cell')
    south,north=ns['south'] & ~boundary,ns['north'] & ~boundary
    assert not (south & north).any()
    accepted=ns['forest'] & ns['matched'] & q.screened_records.gt(0) & q.species_key.isin(roster.species_key) & q.dataset_key.ne('') & q.year.str.fullmatch(r'20[0-9]{2}')
    a,b=q.loc[accepted & south],q.loc[accepted & north]
    assert set(map(tuple,a[ns['K']].to_numpy())).isdisjoint(set(map(tuple,b[ns['K']].to_numpy())))
    info={'sha_source':expected,'excluded_boundary_rows':int((accepted & boundary).sum()),
          'excluded_boundary_records':int(q.loc[accepted & boundary,'screened_records'].sum()),
          'features':ns['features'],'pins':{str(p):v for p,v in ns['pins'].items()}}
    return ns['pairs'],reference,(a,b),roster,ns['features'],info


@lru_cache(maxsize=1)
def load_data():
    """Return south, north pair arrays, integer-indexed species table, feature names."""
    sampler,_,rows,roster,features,_=reconstruct()
    a,b=(sampler(region) for region in rows)
    for d in (a,b):
        assert len(d['years'])==len(d['sources'])==d['ng']
        assert len(d['block_keys']) == d['nb']
        assert np.array_equal(np.unique(np.r_[d['sa'],d['sb']]),np.arange(len(roster)))
    return a,b,roster,features


if __name__ == '__main__':
    from audit import run
    run()
