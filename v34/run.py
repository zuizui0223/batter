from pathlib import Path
from itertools import combinations,permutations
import json,sys,sqlite3
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import clean,z,rate
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
e=pd.read_sql('select * from forest_environment_sources',db)
db.close()
s=e[e.source=='forest'].set_index('landscape_id')[['canopy_m']]
g=e[e.source=='gedi'].set_index('landscape_id')
h=np.arange(2.5,80,5)
for name,row in g.iterrows():
    p=np.array(json.loads(row.pavd_profile))
    assert np.isclose(p.sum()*5,row.pavd_integral) and np.isclose(p[:2].sum()/p.sum(),row.low_0_10_fraction)
    assert np.isclose(np.average(h,weights=p),row.foliage_centroid_m)
    g.loc[name,'spread_m']=np.sqrt(np.average((h-row.foliage_centroid_m)**2,weights=p))
metrics=['canopy_m','spread_m','foliage_centroid_m','low_0_10_fraction']
s=s.join(g[metrics[1:]],how='outer').reindex(sorted(clean.landscape_id.unique()))
v=pd.read_csv(out.parent/'v33/macro.csv')
v=v[v.ref_min.ge(2)&v.gap_oriented.notna()].copy()
assert len(v)==55
v['sign']=np.sign(v.share_diff)
s['v33']=s.index.isin(set(v.forest1)|set(v.forest2))
s.to_csv(out/'structure.csv',float_format='%.10g')
def weighted(d):
    k=['A','B','C','E','forest1','forest2']
    d=d.copy()
    d['w']=1.
    for n in [6,4,2]:
        d.w/=d.groupby(k[:n]).w.transform('sum')
    d.w/=d.w.sum()
    return d
def sets(d):return sorted(set(d.forest1)|set(d.forest2))
def omit(d,f):return d[(d.forest1!=f)&(d.forest2!=f)]
def design(d):
    names=sets(d)
    eye=np.eye(len(names))
    return names,eye[[names.index(x) for x in d.forest2]]-eye[[names.index(x) for x in d.forest1]]
def filtered(d,k):
    ok=s[k].dropna().index
    return d[d.forest1.isin(ok)&d.forest2.isin(ok)]
def base(d):
    return dict(forests=len(sets(d)),rows=len(d),pairs=d.groupby(['A','B']).ngroups,forest_pairs=d.groupby(['forest1','forest2']).ngroups)
def fit(d,k,drop='all'):
    d=weighted(d)
    names,X=design(d)
    X*=d.sign.values[:,None]
    w,y=d.w.values,d.gap_oriented.values
    x=X@s.loc[names,k].values
    mu=w@y
    delta=w@x
    b=(w*(x-delta))@(y-mu)/(w@(x-delta)**2)
    a=mu-b*delta
    r=dict(metric=k,omit=drop,**base(d),raw=mu,mean_structure_difference=delta,slope=b,adjusted=a,explained=mu-a,partial_R2=1-w@(y-a-b*x)**2/(w@(y-mu)**2))
    if drop=='all' and k in metrics[:2]:
        P=np.array(list(permutations(s.loc[names,k].values)))
        xx=P@X.T
        dx=xx@w
        bb=(xx@(w*(y-mu)))/(((xx-dx[:,None])**2)@w)
        assert np.isclose(b,bb[0])
        r.update(labels=len(P),upper_slope=np.mean(bb>=b-1e-9),lower_component=np.mean(bb*dx<=mu-a+1e-9))
    return r
def saturated(d,label):
    d=weighted(d)
    names,X=design(d)
    X*=d.sign.values[:,None]
    w=d.w.values
    y=d.gap_oriented.values
    residual=1-X@np.linalg.lstsq(X*np.sqrt(w[:,None]),np.sqrt(w),rcond=None)[0]
    den=w@residual**2
    return dict(sample=label,**base(d),raw=w@y,remaining_information=den,adjusted=(w*residual)@y/den if den>1e-9 else np.nan)
adj=[];sat=[]
for k in metrics:
    d=filtered(v,k)
    adj.append(fit(d,k))
    if k in metrics[:2]:
        for name in sets(d):adj.append(fit(omit(d,name),k,name))
        sat.append(saturated(d,k))
sat.append(saturated(v,'all'))
pd.DataFrame(adj).to_csv(out/'adjustment.csv',index=False,float_format='%.9g')
pd.DataFrame(sat).to_csv(out/'forest_effects.csv',index=False,float_format='%.9g')
def build(cut):
    rows=[]
    for panel,m in clean[clean.count_total>=cut].groupby('panel_id'):
        m=m.sort_values('taxon_key')
        y=rate(m.upper_count,m.count_total,m.effort_ratio)
        for i,j in combinations(m.index,2):
            rows.append([m.at[i,'taxon_key'],m.at[j,'taxon_key'],m.at[i,'landscape_id'],abs(y[i]-y[j]),panel])
    pair=pd.DataFrame(rows,columns=['A','B','forest','gap','panel'])
    pair=pair.groupby(['A','B','forest']).gap.mean().reset_index()
    contrasts=[]
    for (a,b),f in pair.groupby(['A','B']):
        for u,vv in combinations(f.itertuples(),2):
            contrasts.append((a,b,u.forest,vv.forest,vv.gap-u.gap))
    return pd.DataFrame(contrasts,columns=['A','B','forest1','forest2','dy'])
def slope(d):
    w=1/d.groupby(['A','B']).dx.transform('size')
    return (w*d.dx*d.dy).sum()/(w*d.dx**2).sum()
allrows=[];scores=[];predictions=[]
for cut in (5,10):
    allc=build(cut)
    for k in metrics:
        d=filtered(allc,k).copy()
        d['dx']=d.forest2.map(s[k])-d.forest1.map(s[k])
        b=slope(d)
        fits=[]
        for name in sets(d):
            tr=omit(d,name)
            assert name not in sets(tr)
            beta=slope(tr)
            fits.append(beta)
            test=d[(d.forest1==name)|(d.forest2==name)].copy()
            sign=np.where(test.forest2==name,1,-1)
            test['error0']=test.dy**2
            test['error1']=(test.dy-beta*test.dx)**2
            avg=test.groupby(['A','B'])[['error0','error1']].mean().mean()
            predictions.append(dict(metric=k,cut=cut,held_out=name,training_slope=beta,test_pairs=test.groupby(['A','B']).ngroups,**avg.to_dict()))
        pred=pd.DataFrame(predictions[-len(fits):])
        scores.append(dict(metric=k,cut=cut,**base(d),slope=b,min_slope=min(fits),max_slope=max(fits),rmse0=np.sqrt(pred.error0.mean()),rmse1=np.sqrt(pred.error1.mean()),gain=1-pred.error1.mean()/pred.error0.mean(),improved=(pred.error1<pred.error0).sum()))
    allrows.append(allc.assign(cut=cut))
for name,data in [('contrasts',pd.concat(allrows)),('transfer',pd.DataFrame(scores)),('folds',pd.DataFrame(predictions))]:
    data.to_csv(out/(name+'.csv'),index=False,float_format='%.9g')
transport=[];details=[]
for cut,allc in zip([5,10],allrows):
    for k in metrics:
        d=weighted(filtered(v,k))
        train=filtered(allc,k).copy()
        train['dx']=train.forest2.map(s[k])-train.forest1.map(s[k])
        for (a,b),sub in d.groupby(['forest1','forest2']):
            tr=omit(omit(train,a),b)
            assert not {a,b}&set(sets(tr))
            beta=slope(tr)
            d.loc[sub.index,'pred']=sub.sign*beta*(s.loc[b,k]-s.loc[a,k])
            details.append(dict(metric=k,cut=cut,a=a,b=b,training_pairs=tr.groupby(['A','B']).ngroups,slope=beta))
        assert d.pred.notna().all()
        residual=d.gap_oriented-d.pred
        transport.append(dict(metric=k,cut=cut,**base(d),raw=d.w@d.gap_oriented,predicted=d.w@d.pred,residual=d.w@residual,negative=(residual.groupby([d.A,d.B]).apply(lambda x:x@d.loc[x.index,'w'])<0).sum()))
pd.DataFrame(transport).to_csv(out/'transport.csv',index=False,float_format='%.9g')
pd.DataFrame(details).to_csv(out/'training.csv',index=False,float_format='%.9g')
from common import raw
n=raw[raw.panel_id.isin(clean.panel_id)].set_index(['panel_id','taxon_key'])
def share(p,c,e):
    a=n.loc[(p,c),:]
    b=n.loc[(p,e),:]
    assert a.effort_ratio==b.effort_ratio and a.effort_ratio>0
    u=a.lower_count+a.upper_count/a.effort_ratio
    w=b.lower_count+b.upper_count/b.effort_ratio
    return u/(u+w)
v2=v.copy()
v2.sign=[np.sign(share(r.q,r.C,r.E)-share(r.p,r.C,r.E))*(1 if r.typeC=='inside' else -1) for r in v.itertuples()]
assert v2.sign.notna().all()
v2.gap_oriented=(v2.gap2-v2.gap1)*v2.sign
v2=v2[v2.sign!=0]
def matched(x,label):
    d=weighted(x)
    block=d.groupby(['p','q']).sign
    m=(d.sign*d.w).groupby([d.p,d.q]).transform('sum')/d.groupby(['p','q']).w.transform('sum')
    z=d.sign-m
    active=d[block.transform('nunique')>1]
    return dict(method=label,rows=len(x),reversals=(x.sign!=v.loc[x.index,'sign']).sum(),raw=d.w@d.gap_oriented,informative_rows=len(active),informative_pairs=active.groupby(['A','B']).ngroups,blocks=active.groupby(['p','q']).ngroups,forests=len(sets(active)),matched=(d.w*z)@(d.gap2-d.gap1)/(d.w@z**2))
pd.DataFrame([matched(v,'original'),matched(v2,'effort')]).to_csv(out/'matched.csv',index=False)
pd.DataFrame([fit(v2.pipe(filtered,k),k,'effort') for k in metrics[:2]]).to_csv(out/'effort.csv',index=False)
# Repeat after removing ambiguous focal pairs in a panel contrast.
blocks=[]
for label,t in [('original',v),('effort',v2)]:
    for unique in [False,True]:
        f=t.copy()
        if unique:
            f=f[f.groupby(['p','q','A','B']).sign.transform('nunique')==1]
        f=weighted(f)
        for (p,q),g2 in f.groupby(['p','q']):
            if g2.sign.nunique()!=2:continue
            a,b=[g2[g2.sign==j] for j in [1,-1]]
            avg=lambda x:np.average(x.gap2-x.gap1,weights=x.w)
            blocks.append(dict(method=label,unambiguous=unique,p=p,q=q,rows=len(g2),estimate=(avg(a)-avg(b))/2,information=4*a.w.sum()*b.w.sum()/g2.w.sum()))
blk=pd.DataFrame(blocks)
blk.to_csv(out/'blocks.csv',index=False)
for key,u in blk.groupby(['method','unambiguous']):
    print(key,np.average(u.estimate,weights=u.information))
deletions=[]
for method,f in blk[~blk.unambiguous].groupby('method'):
    for i,r in f.iterrows():
        rest=f.drop(i)
        deletions.append(dict(method=method,p=r.p,q=r.q,share=r.information/f.information.sum(),after_omission=np.average(rest.estimate,weights=rest.information)))
pd.DataFrame(deletions).to_csv(out/'deletions.csv',index=False)
