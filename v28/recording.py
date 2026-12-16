"""Recording-only coverage and fixed directions. python recording.py [repo_root] [out_dir]
No training on the response. The potential training pool uses all digit gaps and
excludes the target forest and both target genera before forming comparisons.
"""
from pathlib import Path
from itertools import combinations
from io import BytesIO
from zipfile import ZipFile
import base64
import sys

import numpy as np
import pandas as pd


def inputs(root):
    p = root/'prospective'
    f = p/'macro_community_fd/wing_call_transfer/functional_layer_manuscript'
    q = f/'all_pair_layer_transfer'
    d = pd.read_csv(q/'field_inventory.csv').query("method=='acoustic' and records>=5 and effort_ratio>0").copy()
    assert len(d)==78 and (d.low+d.high==d.records).all()
    assert not d.duplicated(['forest','species']).any()
    z = p/'bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
    with ZipFile(BytesIO(base64.b64decode(z.read_bytes()))) as archive:
        b = pd.read_csv(archive.open('pair_decisions_v09.csv'))
    b = b.query("method=='acoustic' and paired_counts_known==1 and binomial_archive_key==1 and "
                "effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5")
    joined = d.merge(b, left_on=['forest','species','condition'], right_on=['landscape_id','taxon_key','condition'],
                     validate='1:1')
    assert len(d)==len(b)==len(joined)
    assert np.array_equal(joined[['high','low','effort_ratio_x']].values,
                          joined[['upper_count','lower_count','effort_ratio_y']].values)
    c = pd.read_csv(q/'wing_convergence/castillo2020_table1_means.csv',index_col='species').query("flag=='ok'")
    con = pd.read_csv(p/'voice_vegetation_validation/inputs/conenna_reported_traits.csv',index_col='species')
    tr = pd.read_csv(f/'traits.csv',index_col='species')
    assert all(t.index.is_unique for t in (c,con,tr))
    assert np.array_equal(joined.species.isin(c.index),joined.digit_unflagged==1)
    d['R'] = d.species.map(c.LD3/c.LD5)
    d['vouchers'] = d.species.map(c.n)
    d['PF'] = d.species.map(con['peak.f'])
    d['Band'] = d.species.map(tr.Band)
    d['genus'] = d.species.str.split('_').str[0]
    d['share'] = d.high/(d.high+d.effort_ratio*d.low)
    assert (d[['PF','Band','R']].stack()>0).all()
    return d


def comparisons(d):
    pairs = []
    for (forest,condition), block in d.dropna(subset=['R']).groupby(['forest','condition']):
        assert block.effort_ratio.nunique()==1
        for a,b in combinations(block.sort_values('species').itertuples(),2):
            sign = np.sign(a.high*b.records-b.high*a.records)
            assert sign==np.sign(round(a.share-b.share,12))
            row = dict(forest=forest,condition=condition,a=a.species,b=b.species,ga=a.genus,gb=b.genus,
                       min_records=min(a.records,b.records),min_vouchers=min(a.vouchers,b.vouchers),
                       R_fold=max(a.R,b.R)/min(a.R,b.R),observed=sign)
            for trait, direction in [('R',1),('PF',-1),('Band',-1)]:
                delta = getattr(a,trait)-getattr(b,trait)
                row[trait] = (1+sign*direction*np.sign(delta))/2 if sign else np.nan
            pairs.append(row)
    return pd.DataFrame(pairs)


def score(x,col):
    f = x.groupby(['forest','condition'])[col].mean().groupby(level=0).mean()
    d = x.groupby(['a','b','forest'])[col].mean().groupby(level=[0,1]).mean()
    return f.mean(),d.mean()


def summary(p):
    out = []
    for trait in ['PF','Band']:
        eligible = p.dropna(subset=[trait]).copy()
        support = []
        for r in eligible.itertuples():
            banned = {r.ga,r.gb}
            tr = eligible[(eligible.forest!=r.forest)&~eligible.ga.isin(banned)&~eligible.gb.isin(banned)]
            support.append([tr.forest.nunique(),len(set(tr.a)|set(tr.b)),len(set(tr.ga)|set(tr.gb))])
        cols = ['train_forests','train_species','train_genera']
        eligible[cols] = support
        eligible['passes'] = (eligible[cols]>=[5,8,5]).all(axis=1)
        assert not eligible.passes.any()
        for label,fold,min_n,min_v in [('close5',1.05,5,1),('close2.5',1.025,5,1),
                                     ('close10',1.10,5,1),('all',np.inf,5,1),
                                     ('close5_n10',1.05,10,1),('close5_vouchers2',1.05,5,2)]:
            x = eligible[(eligible.R_fold<=fold+1e-12)&(eligible.min_records>=min_n)&(eligible.min_vouchers>=min_v)]
            bad = x[x.R==0]
            out.append([trait,label,x.forest.nunique(),len(set(x.a)|set(x.b)),len(x[['a','b']].drop_duplicates()),len(x),
                        *score(x,'R'),*score(x,trait),len(bad),sum(bad[trait]==1),sum((x.R==1)&(x[trait]==0)),
                        *x[cols].max().tolist(),sum(x.passes)])
    return pd.DataFrame(out, columns=('trait subset forests taxa dyads comparisons R_forest R_dyad call_forest call_dyad '
                                     'R_errors corrected newly_wrong max_train_forests max_train_species max_train_genera '
                                     'passing_comparisons').split())


if __name__=='__main__':
    here = Path(__file__).resolve().parent
    root = Path(sys.argv[1]) if len(sys.argv)>1 else here.parent
    out = Path(sys.argv[2]) if len(sys.argv)>2 else here
    out.mkdir(exist_ok=True,parents=True)
    d = inputs(root)
    p = comparisons(d)
    s = summary(p)
    for k,a in [('all',d),('digit',d.dropna(subset=['R'])),('digit_PF',d.dropna(subset=['R','PF'])),
                ('digit_Band',d.dropna(subset=['R','Band']))]:
        print(k,'rows, taxa, forests',len(a),a.species.nunique(),a.forest.nunique())
    print('pairs incl ties, ties',len(p),sum(p.observed==0))
    print(s.round(4).to_string(index=False))
    p.to_csv(out/'recording_pairs.csv', index=False)
    s.to_csv(out/'recording_scores.csv', index=False)
