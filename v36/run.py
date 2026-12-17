from pathlib import Path
import sys
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import clean,raw,rate
v=pd.read_csv(out.parent/'v33/macro.csv').query('ref_min>=2').dropna(subset=['gap_oriented']).copy()
assert len(v)==55
clean['y']=rate(clean.upper_count,clean.count_total,clean.effort_ratio)
site=clean.groupby(['landscape_id','taxon_key']).y.mean().unstack()
Y=clean.pivot(index='taxon_key',columns='panel_id',values='y')
N=clean.pivot(index='taxon_key',columns='panel_id',values='count_total')
n=raw[raw.panel_id.isin(clean.panel_id)].set_index(['panel_id','taxon_key'])
def eff(p,c):
    r=n.loc[(p,c),:]
    return r.lower_count+r.upper_count/r.effort_ratio
def sign(x):return 0 if abs(x)<1e-9 else int(np.sign(x))
def derive(r,correct=False):
    mid,ext=(r.C,r.E) if r.typeC=='inside' else (r.E,r.C)
    ref=site.drop(index=[r.forest1,r.forest2]).mean()
    H,L=sorted([r.A,r.B],key=ref.get,reverse=True)
    assert ref[H]>ref[mid]>ref[L] and not ref[L]<=ref[ext]<=ref[H]
    direction=sign(eff(r.q,mid)*eff(r.p,ext)-eff(r.p,mid)*eff(r.q,ext)) if correct else sign(r.share_diff)
    assert direction
    x,y=(r.p,r.q) if direction>0 else (r.q,r.p)
    h0,l0=Y.loc[[H,L],x];h1,l1=Y.loc[[H,L],y]
    aux=Y[[x,y]].dropna().drop(index=[H,L,mid,ext],errors='ignore')
    background=(aux[y]-aux[x]).mean()
    m=ref[mid]
    upper=max(h0,l0)-max(h1,l1)
    lower=min(h1,l1)-min(h0,l0)
    down=h0-h1;up=l1-l0
    reversal=2*(max(0,l0-h0)-max(0,l1-h1))
    shrink=upper+lower
    order=sign(h0-l0)*sign(h1-l1)
    rank='tie' if order==0 else 'cross' if order<0 else 'aligned' if h0>l0 else 'opposite'
    kind='expand' if sign(shrink)<0 else 'same' if not sign(shrink) else 'both' if sign(upper)>0 and sign(lower)>0 else 'upper' if sign(upper)>0 else 'lower'
    return dict(A=r.A,B=r.B,C=r.C,E=r.E,forest1=r.forest1,forest2=r.forest2,low=x,high=y,H=H,L=L,mid=mid,ref_H=ref[H],ref_L=ref[L],target=m,
        n_min=N.loc[[H,L],[x,y]].min().min(),candidate_min=min(r.nC1,r.nC2,r.nE1,r.nE2),
        H0=h0,H1=h1,L0=l0,L1=l1,rank=rank,kind=kind,upper=upper,lower=lower,shrink=shrink,H_down=down,L_up=up,
        reversal=reversal,H_closer=abs(h0-m)-abs(h1-m),L_closer=abs(l0-m)-abs(l1-m),
        background=background,others=len(aux),H_net=down+background,L_net=up-background)
keys=['A','B','C','E','forest1','forest2']
def weights(d):
    w=pd.Series(1.,index=d.index)
    for k in [6,4,2]:
        w/=w.groupby([d[c] for c in keys[:k]]).transform('sum')
    return w/w.sum()
d=pd.DataFrame([derive(r) for r in v.itertuples()])
dc=pd.DataFrame([derive(r,True) for r in v.itertuples()])
assert np.allclose(d.shrink,-v.gap_oriented)
metrics=['shrink','upper','lower','H_down','L_up','reversal','H_closer','L_closer','background','H_net','L_net']
d['weight']=weights(d)
d.to_csv(out/'rows.csv',index=False,float_format='%.10g')
def stats(g):
    w=weights(g)
    return dict(rows=len(g),pairs=g.groupby(['A','B']).ngroups,**{k:w@g[k] for k in metrics})
def pairs(g):
    return g.groupby(keys)[metrics].mean().groupby(level=[0,1,2,3]).mean().groupby(level=[0,1]).mean()
p=pairs(d)
p.to_csv(out/'pairs.csv',float_format='%.9g')
assert np.allclose(p.mean().iloc[:8],list(stats(d).values())[2:10])
tests={'all':d,'effort':dc,'focal10':d[d.n_min>=10],'candidates5':d[d.candidate_min>=5],'aligned':d[d['rank']=='aligned'],'unchanged_rank':d[d['rank'].isin(['aligned','opposite'])],'shrinking':d[d.shrink>1e-9],'control':d[d.others>0],'aligned_control':d[(d['rank']=='aligned')&(d.others>0)]}
for name in sorted(set(d.forest1)|set(d.forest2)):
    tests['omit_'+name]=d[(d.forest1!=name)&(d.forest2!=name)]
for name in sorted(set(d.A)|set(d.B)):
    tests['omit_focal_'+name]=d[(d.A!=name)&(d.B!=name)]
tests['omit_Amana_Paracou_link']=d[~((d.forest1=='Amana')&(d.forest2=='Paracou'))]
pd.DataFrame([dict(test=k,**stats(g)) for k,g in tests.items() if len(g)]).to_csv(out/'summary.csv',index=False,float_format='%.9g')
rows=[]
for (rank,kind),g in d.groupby(['rank','kind']):
    rows.append(dict(rank=rank,kind=kind,rows=len(g),weight=g.weight.sum(),contribution=g.weight@g.shrink,upper=g.weight@g.upper,lower=g.weight@g.lower))
pd.DataFrame(rows).to_csv(out/'patterns.csv',index=False)
