from pathlib import Path
import sys
from functools import lru_cache
import pandas as pd
import numpy as np
from scipy.special import gammaln,softmax
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import clean,rate
d=pd.read_csv(out/'rows.csv')
clean['y']=rate(clean.upper_count,clean.count_total,clean.effort_ratio)
site=clean.groupby(['landscape_id','taxon_key']).y.mean().unstack()
P=clean.set_index(['panel_id','taxon_key'])
Y=clean.pivot(index='taxon_key',columns='panel_id',values='y')
def choose(n,k):return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
@lru_cache(None)
def distribution(x,y,key):
    a=P.loc[(x,key),:];b=P.loc[(y,key),:]
    n,m=int(a.count_total),int(b.count_total)
    s=int(a.upper_count+b.upper_count)
    i=np.arange(max(0,s-m),min(s,n)+1)
    w=softmax(choose(n,i)+choose(m,s-i)+i*np.log(a.effort_ratio/b.effort_ratio))
    assert np.isclose(w.sum(),1)
    return rate(i,n,a.effort_ratio),rate(s-i,m,b.effort_ratio),w
rows=[]
for r in d.itertuples():
    h,j,u=distribution(r.low,r.high,r.H)
    l,k,v=distribution(r.low,r.high,r.L)
    gap=u@(np.abs(h[:,None]-l)-np.abs(j[:,None]-k))@v
    item=dict(A=r.A,B=r.B,low=r.low,high=r.high,H=r.H,L=r.L,weight=r.weight,
        expected_H_down=u@(h-j),expected_L_up=v@(k-l),expected_shrink=gap)
    sub=site.drop(index=[r.forest1,r.forest2])
    ref=sub.mean().where(sub.count()>=2).dropna()
    others=Y[[r.low,r.high]].dropna().drop(index=[r.A,r.B,r.C,r.E],errors='ignore')
    pool=ref.loc[ref.index.intersection(others.index)]
    if len(pool):
        for key,tag in [(r.H,'H'),(r.L,'L')]:
            delta=(pool-ref[key]).abs()
            name=delta.idxmin()
            item[tag+'_control']=name
            item[tag+'_distance']=delta[name]
            item[tag+'_control_down']=others.at[name,r.low]-others.at[name,r.high]
    rows.append(item)
a=pd.DataFrame(rows)
a.to_csv(out/'audit.csv',index=False,float_format='%.10g')
def weights(g):
    w=pd.Series(1.,index=g.index)
    for keys in [['A','B','C','E','forest1','forest2'],['A','B','C','E'],['A','B']]:
        w/=w.groupby([g[c] for c in keys]).transform('sum')
    return w/w.sum()
est=[]
for tag,f in [('all',d),('no_Amana',d[(d.forest1!='Amana')&(d.forest2!='Amana')]),('focal10',d[d.n_min>=10]),('aligned',d[d['rank']=='aligned'])]:
    w=weights(f)
    b=a.loc[f.index]
    est.append(dict(test=tag,rows=len(f),pairs=f.groupby(['A','B']).ngroups,**{k:w@f[k] for k in ['H_down','L_up','shrink']},**{k:w@b[k] for k in ['expected_H_down','expected_L_up','expected_shrink']}))
pd.DataFrame(est).to_csv(out/'expected.csv',index=False)
ctrl=[]
for tag in ['H','L']:
    for tol in [100,10,5]:
        for omit in ['none','Amana']:
            g=d[(a[tag+'_distance']<=tol)&(d.forest1!=omit)&(d.forest2!=omit)]
            if g.empty:continue
            w=weights(g)
            focal=w@g.H_down if tag=='H' else -w@g.L_up
            control=w@a.loc[g.index,tag+'_control_down']
            ctrl.append(dict(role=tag,tolerance=tol,omit=omit,rows=len(g),pairs=g.groupby(['A','B']).ngroups,mean_distance=w@a.loc[g.index,tag+'_distance'],focal_down=focal,control_down=control,net_down=focal-control))
pd.DataFrame(ctrl).to_csv(out/'matched.csv',index=False,float_format='%.9g')
for keys,name in [(['H'],'species'),(['forest1','forest2'],'forests')]:
    table=[]
    for k,g in d.groupby(keys):
        table.append(dict(zip(keys,k),rows=len(g),weight=g.weight.sum(),**{j:g.weight@g[j] for j in ['H_down','L_up','reversal','shrink']}))
    pd.DataFrame(table).to_csv(out/(name+'.csv'),index=False,float_format='%.9g')
tests={'L_not_double_zero':~((d.L0==0)&(d.L1==0)),'all_interior':((d[['L0','L1','H0','H1']]>0)&(d[['L0','L1','H0','H1']]<100)).all(axis=1),'both_refs_interior':(d.ref_L>=10)&(d.ref_H<=90)}
checks=[]
for key,m in tests.items():
    for drop in ['none','Amana']:
        g=d[m&(d.forest1!=drop)&(d.forest2!=drop)]
        if g.empty:continue
        w=weights(g)
        checks.append(dict(test=key,omit=drop,rows=len(g),pairs=g.groupby(['A','B']).ngroups,**{j:w@g[j] for j in ['H_down','L_up','upper','lower','shrink']}))
pd.DataFrame(checks).to_csv(out/'boundary.csv',index=False)
