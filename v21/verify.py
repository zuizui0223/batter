"""Rebuild discordant comparisons directly from species sets and verify the estimate."""
import pandas as pd,numpy as np,io,zipfile,base64
from pathlib import Path
from itertools import combinations
o=Path(__file__).resolve().parent
z=o.parent/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))).open('pair_decisions_v09.csv'))
a=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and joint_JDF==1 and digit_unflagged==1")
features=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t=a.groupby('taxon_key')[features].first()
t=t/t.std()
r={p:g.set_index('taxon_key') for p,g in a.groupby('panel_id') if len(g)>=3}
rows=[]
for x,y in combinations(t.index,2):
    panels=[p for p,g in r.items() if x in g.index and y in g.index]
    if len(panels)<2:continue
    scores=np.maximum(((t-t.loc[x])**2).sum(axis=1),((t-t.loc[y])**2).sum(axis=1)).drop([x,y]).sort_values()
    assert scores.iloc[2]<scores.iloc[3]
    near=set(scores.index[:3])
    def obs(p):
        g=r[p].loc[[x,y]]
        u=g.upper_count/(g.upper_count+g.lower_count*g.effort_ratio)
        return abs(u.iloc[0]-u.iloc[1])*100,g.count_total.min(),len(r[p])-2,g.effort_ratio.iloc[0]
    for h in panels:
        if not near.intersection(r[h].index):continue
        for l in panels:
            if h.split('|')[0]==l.split('|')[0] or near.intersection(r[l].index):continue
            g,n,m,e=obs(h);j,k,s,u=obs(l)
            rows.append([x,y,h,l,tuple(sorted([h.split('|')[0],l.split('|')[0]])),g-j,min(n,k),m-s,max(m/s,s/m),max(e/u,u/e)])
d=pd.DataFrame(rows,columns='species_a species_b panel_yes panel_no link delta minN diff fold effort'.split())
q=pd.read_csv(o/'comparisons.csv')
keys=['species_a','species_b','panel_yes','panel_no']
pd.testing.assert_series_equal(d.set_index(keys).delta.sort_index(),q.set_index(keys).delta.sort_index())
def stats(label,w):
    f=w.groupby(keys[:2]+['link'])[['delta','diff']].mean().groupby(level=[0,1]).mean()
    return [label,len(w),len(f),len(set(w.panel_yes.str.split('|').str[0])|set(w.panel_no.str.split('|').str[0])),f.delta.mean(),f['diff'].mean()]
out=pd.DataFrame([stats('all',d),stats('both10',d[d.minN>=10]),stats('other comparisons',d[d.minN<10]),stats('within2species',d[d['diff'].abs()<=2]),stats('within2fold',d[d.fold<=2]),stats('within2fold_effort',d[d.effort<=2]),stats('both_within2fold',d[(d.fold<=2)&(d.effort<=2)])],columns='set comparisons pairs forests beta richness_diff'.split())
assert np.allclose(out.beta[:2],pd.read_csv(o/'summary.csv').beta.iloc[[0,3]])
out.to_csv(o/'matched.csv',index=False)
print(out.to_string(index=False))
