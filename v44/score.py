import pandas as pd,numpy as np
from pathlib import Path
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'predictions.csv')
cols=['fixed0','fixed1','cond0','cond1']
assert not d.duplicated(['model','holdout','panel','first','second']).any()
assert d.ok.equals(d[cols].notna().all(axis=1))
scores=[];forests=[]
def calc(model,level,group,b):
    if b.empty:return
    f=b.groupby(['forest','panel'])[cols].mean().groupby(level=0).mean()
    pair=b.groupby(['first','second','forest'])[cols].mean().groupby(level=[0,1]).mean()
    delta=f.cond1-f.cond0
    nsp=len(set(b['first'])|set(b['second']))
    scores.append([model,level,group,len(b),len(pair),nsp,len(f),*f.mean(),*pair.mean(),(delta>1e-10).sum(),(delta< -1e-10).sum(),delta.mean()])
    if group=='all':
        forests.append(f.assign(model=model,holdout=level).reset_index())
for model,g in d.groupby('model'):
    counts=g.groupby(['panel','first','second']).ok.transform('min')
    for level,b in g[g.ok].groupby('holdout'):
        calc(model,level,'all',b)
        calc(model,level,'common',b[counts.loc[b.index]])
        calc(model,level,'capture',b[b.method=='capture'])
        calc(model,level,'same_genus',b[b.same_genus])
        calc(model,level,'same_detail',b[b.same_detail])
        calc(model,level,'different_detail',b[~b.same_detail])
        if level=='forest':
            reference=pd.read_csv(p.parent/'v43/folds.csv').query('model==@model').set_index('panel').sort_index()
            measured=b.groupby('panel')[cols].mean().sort_index()
            assert reference.index.equals(measured.index)
            np.testing.assert_allclose(measured,reference[['acc0','acc1','conditional0','conditional1']],atol=1e-8)
f=pd.concat(forests)
f.to_csv(p/'forests.csv',index=False)
s=pd.DataFrame(scores,columns='model holdout subset scored pairs species forests fixed0 fixed1 cond0 cond1 pair_fixed0 pair_fixed1 pair_cond0 pair_cond1 better worse change'.split())
s.to_csv(p/'scores.csv',index=False)
print(s.query("subset=='all' or (model=='main' and holdout=='genus')").round(4).to_string(index=False))
# Reconstruct observation sets independently using the frozen counts and eligibility flags.
import sys
sys.path.insert(0,str(p.parent/'v27'))
from common import raw,rate
audit=pd.read_csv(p.parent/'v43/audit.csv').query('usable and diet_ok').set_index('key')
q=raw.query("count_total>=5 and effort_ratio>0 and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and absolute_effort_ratio_conflict==0").join(audit,on='taxon_key',how='inner')
q['u']=rate(q.upper_count,q.count_total,q.effort_ratio)
q=q[q.groupby('panel_id').u.transform('nunique')>1]
assert len(q)==187
lookup=q.set_index(['panel_id','sp']).u
rat=q.groupby('sp').ratio.first()
gen=lambda s:s.split('_')[0]
def available(key):
    forest,left,right=key
    z=q[(q.landscape_id!=forest)&~q.sp.isin([left,right])]
    # Original genus labels may differ after synonym reconciliation.
    gs=set(z[z.groupby('panel_id').u.transform('nunique')>1].sp.map(gen))
    return int(gen(left) in gs)+int(gen(right) in gs)
a=d.query("model=='main' and holdout=='species'").copy()
a['congeners']=[available(key) for key in a[['forest','first','second']].itertuples(index=False,name=None)]
a['rule']=[.5+.5*np.sign((rat[i]-rat[j])*(lookup[k,i]-lookup[k,j])) for k,i,j in a[['panel','first','second']].itertuples(index=False,name=None)]
b=d.query("model=='main' and holdout=='genus'").merge(a[['panel','first','second','congeners','rule']],on=['panel','first','second'],validate='one_to_one')
def balanced(z):return z.groupby(['forest','panel'])[['cond0','cond1','rule']].mean().groupby(level=0).mean().mean()
checks=[]
for s in [a,b]:
    l=s.holdout.iloc[0]
    for k,h in [('all',s),*s.groupby('congeners')]:
        checks.append([l,str(k),len(h),h.forest.nunique(),*balanced(h)])
    for genus in sorted(set(s['first'].map(gen))|set(s.second.map(gen))):
        h=s[(s['first'].map(gen)!=genus)&(s.second.map(gen)!=genus)]
        checks.append([l,'omit_'+genus,len(h),h.forest.nunique(),*balanced(h)])
c=pd.DataFrame(checks,columns='holdout group n forests cond0 cond1 rule'.split())
c['gain']=c.cond1-c.cond0
print(c[~c.group.str.startswith('omit')].to_string(index=False))
print(c[c.group.str.startswith('omit')].groupby('holdout').gain.agg(['min','max']))
c.to_csv(p/'support.csv',index=False)
