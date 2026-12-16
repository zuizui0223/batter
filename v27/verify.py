"""Reconstruct v24, check matched contrasts and signed-exposure calculations."""
import pandas as pd
import numpy as np
from itertools import combinations
from common import root,clean,archive,out,rate
from scipy.spatial.distance import cdist
# v24's ten evaluation forests, read from the v23 replay.
sites='Amana BDFFP Caparu Madre_Selva Mocoa Paracou Paranapiacaba RioDoce Rio_Itaya SaltoMorato'.split()
c=clean[clean.landscape_id.isin(sites)].copy()
c['y']=rate(c.upper_count,c.count_total,c.effort_ratio)
s=c.groupby(['landscape_id','taxon_key']).y.mean().unstack()
s=s.loc[:,s.notna().sum()>=3]
assert s.shape==(10,26) and s.notna().sum().sum()==119
g={}
for f,r in s.iterrows():
    vals=r.dropna().to_dict()
    g[f]={(i,j):vals[i]-vals[j] for i,j in combinations(sorted(vals),2)}
naive={f:np.abs(list(z.values())).mean() for f,z in g.items()}
rows=[]
for f,z in g.items():
    base=np.mean([a for k,a in naive.items() if f!=k])
    for pair,y in z.items():
        x=[z0[pair] for h,z0 in g.items() if f!=h and pair in z0]
        if len(x)<2 or abs(y)<1.e-10:continue
        rank=.5*(1+np.sign(y)*np.sign(np.round(np.mean(x),10)))
        rows.append([f,*pair,rank,abs(np.mean(np.abs(x))-abs(y)),abs(base-abs(y))])
df=pd.DataFrame(rows,columns='forest a b rank width_mae baseline_mae'.split())
assert len(df)==630 and len(df[['a','b']].drop_duplicates())==184
r=df.groupby('forest').agg(n=('rank','size'),rank=('rank','mean'),width_mae=('width_mae','mean'),baseline_mae=('baseline_mae','mean'))
assert np.allclose(r[['rank','width_mae','baseline_mae']].mean(),[.778898186257295,18.1226647684485,19.008395634163143])
r.to_csv(out/'v24_check.csv')
def read(name):return pd.read_csv(out/(name+'.csv'))
x=read('repeat_dyads').query("kind=='season' and threshold==5")
assert len(x)==36 and sum(x.gap_q<x.gap_p)==27
assert np.allclose([x.gap_p.mean(),x.gap_q.mean(),x.within.mean()],[41.0624271,23.6648206,27.711579])
d=x.dropna(subset=['between'])
assert len(d)==26 and np.allclose([d.within.mean(),d.between.mean()],[24.789397,27.302037])
h=read('repeat_external').query("kind=='season' and threshold==5")
assert h.external.nunique()==9
for rec in d.itertuples():
    v=h[(h.a==rec.a)&(h.b==rec.b)]
    assert len(v)==rec.external_forests and np.isclose(v.mean_cross.mean(),rec.between)
exact=read('season_exact').query('effort_ratio==.3 and rho==0').sort_values('threshold')
assert exact.tables.to_list()==[503023,441]
assert np.allclose(exact.upper_tail,[.03281103799968,.00603943200328])
post=read('season_signed').query('effort_ratio==.3 and rho==0').sort_values('threshold')
assert np.allclose(post.low_minus_high,[17.39760651,9.64715459])
u=read('direction_rows')
assert len(u)==95 and u.landscape_id.nunique()==12 and np.allclose(u.groupby('landscape_id').weight.sum(),1)
b=archive.query('joint_JDF==1 and digit_unflagged==1')
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t=b.groupby('taxon_key')[cols].first()
t=t/t.std()
for v in u.itertuples():
    near=(t-t.loc[v.taxon_key]).pow(2).sum(axis=1).drop(v.taxon_key).sort_values().index[:3]
    other=b[(b.panel_id==v.panel_id)&(b.taxon_key!=v.taxon_key)]
    num=den=0.
    for j in other.itertuples():
        if j.taxon_key in near:
            den+=j.count_total
            num+=j.count_total*(j.upper_count-j.effort_ratio*j.lower_count)/(j.upper_count+j.effort_ratio*j.lower_count)
    assert np.allclose([num,den],np.array([v.near_signed,v.near_share])*other.count_total.sum())
assert np.allclose(read('direction_fits').iloc[0][['near_only','near','far']].astype(float),[1.38788664,1.62871185,2.78030997])
v=read('third_null').iloc[0]
assert v.pairs==162 and v.rows==456 and np.isclose(v.observed,-.80609109)
e=pd.read_csv(root/'expected/expected_fits.csv').iloc[0]
assert e.rows==95 and np.isclose(e.near_minus_remaining,-1.45396868)
print('Verified v24, panel matches, conditional tests, 95 exposure rows, dyad and other-forest diagnostics.')
