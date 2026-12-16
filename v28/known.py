"""Transfer a known pair's order from other forests. Use python v28/known.py."""
from pathlib import Path
from itertools import combinations
import base64
import io
import sys
import zipfile

import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
root=Path(sys.argv[1]) if len(sys.argv)>1 else out.parent
pair=['high','low']


def samples():
    p=root/'prospective'
    z=p/'bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
    with zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))) as archive:
        a=pd.read_csv(archive.open('pair_decisions_v09.csv'))
    w=p/'macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence'
    c=pd.read_csv(w/'castillo2020_table1_means.csv',index_col='species').query("flag=='ok'")
    b=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and digit_unflagged==1 and count_total>=5")
    b=b[b.taxon_key.isin(c.index)&~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])].copy()
    b['r']=b.taxon_key.map(c.LD3/c.LD5)
    b['share']=100*b.upper_count/(b.upper_count+b.effort_ratio*b.lower_count)
    assert (b.lower_count+b.upper_count==b.count_total).all()
    assert not b.duplicated(['taxon_key','panel_id']).any()
    rows=[]
    for panel,data in b.groupby('panel_id'):
        assert data.landscape_id.nunique()==data.effort_ratio.nunique()==1
        for h,l in combinations(data.sort_values('r',ascending=False).itertuples(),2):
            assert h.r>l.r
            obs=np.sign(h.upper_count*l.count_total-l.upper_count*h.count_total)
            assert obs==np.sign(round(h.share-l.share,10))
            if obs:
                rows.append([h.taxon_key,l.taxon_key,h.landscape_id,panel,h.r/l.r,
                             min(h.count_total,l.count_total),h.share-l.share,obs])
    d=pd.DataFrame(rows,columns='high low forest panel ratio min_n gap observed'.split())
    assert len(d)==769 and len(d[pair].drop_duplicates())==455
    return d


def forecast(d):
    # Mean of non-tied, jointly observed panel gaps in a forest. One vote per forest.
    g=d.groupby(pair+['forest'],as_index=False).gap.mean()
    assert (g.gap.abs()>1e-10).all()
    g['vote']=np.sign(g.gap)
    gp=g.groupby(pair)
    g['others']=gp.forest.transform('size')-1
    g=g.assign(train_gap=gp.gap.transform('sum')-g.gap,train_vote=gp.vote.transform('sum')-g.vote)
    g=g[g.others>0].copy()
    g['train_gap']/=g.others
    # Direct held-forest filtering verifies the grouped subtraction for all folds.
    for _,t in g.groupby(pair):
        for row in t.itertuples():
            train=t[t.forest!=row.forest]
            assert len(train)==row.others and np.isclose(train.gap.mean(),row.train_gap)
            assert train.vote.sum()==row.train_vote
    q=d.merge(g.drop(columns=['gap','vote']),on=pair+['forest'],validate='m:1')
    q['R']=(1+q.observed)/2
    for v in ['gap','vote']:
        q[v+'_hit']=.5+.5*q.observed*np.sign(q['train_'+v].round(10))
    return q


def scores(d,v):
    h=d.copy()
    h['alt']=h[v+'_hit']
    h['gain']=h.alt-h.R
    # Tied predictions receive half-credit. Record exact switches and ties separately.
    h['fix']=h.gain.eq(1)
    h['lost']=h.gain.eq(-1)
    h['tie_fix']=h.gain.eq(.5)
    h['tie_lost']=h.gain.eq(-.5)
    cols=['R','alt','gain']
    f=h.groupby(['forest','panel'])[cols].mean().groupby(level=0).mean()
    g=h.groupby(pair+['forest'])[cols].mean().groupby(level=[0,1]).mean()
    assert np.isclose(h.gain.sum(),h['fix'].sum()-h.lost.sum()+.5*(h.tie_fix.sum()-h.tie_lost.sum()))
    drop=(f.gain.sum()-f.gain)/(len(f)-1) if len(f)>1 else np.array([np.nan])
    return [len(set(h.high)|set(h.low)),len(f),len(g),len(h),*f.mean(),*g.mean(),int(h['fix'].sum()),
            int(h.lost.sum()),int(h.tie_fix.sum()),int(h.tie_lost.sum()),int((f.gain>1e-10).sum()),
            int((f.gain < -1e-10).sum()),min(drop),max(drop)]


def main():
    d=samples()
    rows=[]
    preds=[]
    for k in [5,10]:
        x=forecast(d[d.min_n>=k])
        preds.append(x.assign(cutoff=k))
        for n in [2,1]:
            y=x[x.others>=n]
            for threshold in [1.05,1.025,1.10]:
                items=[('near',y[y.ratio<=threshold]),('far',y[y.ratio>threshold])]
                if threshold==1.05:
                    items+=[('all',y)]
                for label,m in items:
                    if len(m)==0:
                        continue
                    for v in ['gap','vote']:
                        rows.append([k,n,threshold,label,v,*scores(m,v)])
    cols=('cutoff min_other_forests ratio group method taxa forests dyads records '
          'R_forest alt_forest gain_forest R_dyad alt_dyad gain_dyad fixes losses '
          'wrong_to_tie correct_to_tie improved_forests worse_forests min_eval_drop max_eval_drop')
    tab=pd.DataFrame(rows,columns=cols.split())
    tab.to_csv(out/'known.csv',index=False)
    pd.concat(preds).to_csv(out/'known_predictions.csv',index=False)
    print(tab.query('ratio==1.05').round(4).to_string(index=False))


if __name__=='__main__':
    main()
