"""Apply PR122's Silva et al. (2020) Table 1 correction, fail on unexpected input.
Works on pre- or post-correction layer_records; no changes to binary forest_species.
"""
from pathlib import Path
import numpy as np
import pandas as pd

PATCH = Path(__file__).resolve().parents[2]/'analysis/conditional_niche_width_v1/bdffp_patch.csv'
KEY = ['record_id','source_id','name_original','layer']
COLS = ['layer_rank','layer_rel','count']

def apply_bdffp(frame):
    out=frame.copy()
    patch=pd.read_csv(PATCH)
    assert len(patch)==185 and not patch.duplicated(KEY).any()
    idx=pd.MultiIndex.from_frame(out[KEY].astype(str))
    target=pd.MultiIndex.from_frame(patch[KEY].astype(str))
    assert idx.is_unique
    loc=idx.get_indexer(target)
    assert (loc>=0).all(), 'BDFFP patch keys missing; audit source rebuild'
    values=out.iloc[loc][COLS].to_numpy(float)
    old=patch[[c+'_old' for c in COLS]].to_numpy(float)
    new=patch[[c+'_new' for c in COLS]].to_numpy(float)
    valid=np.isclose(values,old).all(axis=1)|np.isclose(values,new).all(axis=1)
    assert valid.all(), 'Unexpected BDFFP source values'
    out.iloc[loc,out.columns.get_indexer(COLS)]=new
    b=out[out.source_id.str.startswith('A2:bdffp_2020',na=False)]
    assert b.groupby('source_id')['count'].sum().tolist()==[1308,1769]
    assert b.groupby(['source_id','layer_rank'])['count'].sum().tolist()==[1045,92,110,61,1316,170,238,45]
    assert np.allclose(b.layer_rank,b.layer.map({'u':0,'lm':1,'um':2,'sc':3}))
    return out

if __name__=='__main__':
    import sys
    a=pd.read_csv(sys.argv[1],low_memory=False)
    b=apply_bdffp(a)
    pd.testing.assert_frame_equal(b,apply_bdffp(b))
    print('changed rows:',int((~np.isclose(a[COLS],b[COLS],equal_nan=True).all(axis=1)).sum()))
