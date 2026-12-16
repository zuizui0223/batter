from pathlib import Path
from itertools import combinations
import sys,sqlite3
import pandas as pd
import numpy as np
from scipy.spatial.distance import cdist
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import archive,clean,rate,z,raw
d=pd.read_csv(out.parent/'v32/candidates.csv').dropna(subset=['change'])
d=d[d.cut>=5]
clean['y']=rate(clean.upper_count,clean.count_total,clean.effort_ratio)
site=clean.groupby(['landscape_id','taxon_key']).y.mean().unstack()
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
x=pd.read_sql("select * from native_observations where view_id='amana_capture_annex'",db)
x['key']=x.taxon_original.str.lower().str.replace(' ','_',regex=False)
local={}
for p in ['tf_dry','igapo_dry','varzea_dry']:
    m=x[x.panel_id==p].pivot(index='key',columns='layer',values='count')
    local[p]=rate(m.high,m.high+m.low,.3)
for p in ['flooded2012','nonflooded2012']:
    m=raw[(raw.landscape_id=='Madre_Selva')&(raw.condition==p)].set_index('taxon_key')
    local[p]=rate(m.upper_count,m.count_total,m.effort_ratio)
def classify(vals):
    a,b,c=vals
    if not np.isfinite(vals).all():return 'unknown'
    if min(abs(a-b),abs(a-c),abs(b-c))<1e-9:return 'tie'
    return 'inside' if min(a,b)<c<max(a,b) else 'outside'
keys=['forest','cut','limit','A','B','third']
rows=[]
for k,f in d.groupby(keys):
    h=site.drop(index=k[0]).reindex(columns=list(k[3:]))
    pos=h.mean().values
    cls=classify(pos)
    drops=[classify(h.drop(index=s).mean().values) for s in h.dropna(how='all').index]
    positions=[]
    for r in f.itertuples():
        y=local[r.q if r.switch==1 else r.p].loc[list(k[3:])].values
        assert np.isclose(abs(y[0]-y[1]),r.second if r.switch==1 else r.first) and np.isfinite(y).all()
        positions.append(classify(y))
    rows.append(dict(zip(keys,k),nA=h.iloc[:,0].count(),nB=h.iloc[:,1].count(),nC=h.iloc[:,2].count(),
        ref_min=h.count().min(),yA=pos[0],yB=pos[1],yC=pos[2],external=cls,
        stable=all(v==cls for v in drops) and cls in ['inside','outside'],
        local=positions[0] if len(set(positions))==1 else 'mixed',change=f.change.mean(),adjusted=f.adjusted.mean(),disjoint=f.disjoint.mean()))
tri=pd.DataFrame(rows)
tri.to_csv(out/'triads.csv',index=False,float_format='%.9g')
summary=[]
for (forest,cut,limit),f in tri.groupby(keys[:3]):
    for label,sel in [('external2',f.ref_min>=2),('external1',f.ref_min>=1),('stable2',(f.ref_min>=2)&f.stable),('local',f.ref_min>=0)]:
        g=f[sel]
        mode=g['local' if label=='local' else 'external']
        a,b=g[mode=='inside'],g[mode=='outside']
        summary.append(dict(forest=forest,cut=cut,limit=limit,method=label,total=len(f),inside=len(a),outside=len(b),unresolved=len(f)-len(a)-len(b),
              third_in=a.third.nunique(),third_out=b.third.nunique(),raw_in=a.change.mean(),raw_out=b.change.mean(),adj_in=a.adjusted.mean(),adj_out=b.adjusted.mean(),contrast=a.adjusted.mean()-b.adjusted.mean()))
pd.DataFrame(summary).to_csv(out/'summary.csv',index=False,float_format='%.9g')
# Same four named species observed in both forests, no zero filling.
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t=archive.query('joint_JDF==1 and digit_unflagged==1')[['taxon_key']+cols].drop_duplicates().set_index('taxon_key').sort_index()
D=cdist(t/t.std(),t/t.std())
assert len(t)==29
valid=raw[raw.landscape_id.isin(site.index)&raw.taxon_key.isin(t.index)&raw.panel_id.isin(clean.panel_id.unique())&(raw.count_total>=1)].copy()
assert not valid.duplicated(['panel_id','taxon_key']).any()
records=[]
for i,j in combinations(range(len(t)),2):
    a,b=t.index[[i,j]]
    ds=np.maximum(D[i],D[j]);ds[[i,j]]=np.inf
    near=t.index[ds.argsort(kind='stable')[:3]]
    obs=[]
    for pid,g in clean[clean.taxon_key.isin([a,b])].groupby('panel_id'):
        if len(g)!=2:continue
        n=valid[valid.panel_id==pid].set_index('taxon_key').count_total
        obs.append((g.landscape_id.iloc[0],pid,g.y.max()-g.y.min(),n))
    for (s,p,g,n),(r,q,h,m) in combinations(obs,2):
        if s==r:continue
        ref=site.drop(index=[s,r])
        for c,e in combinations(near,2):
            if not {c,e}<=set(n.index)&set(m.index):continue
            sub=ref.reindex(columns=[a,b,c,e])
            u,v,w,l=sub.mean()
            mc,me=classify([u,v,w]),classify([u,v,l])
            delta=100*(m[c]/(m[c]+m[e])-n[c]/(n[c]+n[e]))
            if me=='inside':delta=-delta
            contrast={mc,me}=={'inside','outside'}
            records.append(dict(A=a,B=b,C=c,E=e,forest1=s,forest2=r,p=p,q=q,nC1=n[c],nE1=n[e],nC2=m[c],nE2=m[e],gap1=g,gap2=h,ref_min=sub.count().min(),typeC=mc,typeE=me,share_diff=delta if contrast else None,gap_oriented=(h-g)*np.sign(delta) if contrast and abs(delta)>1e-9 else None))
macro=pd.DataFrame(records)
macro.to_csv(out/'macro.csv',index=False,float_format='%.9g')
# Exact label diagnostic conditional on numbers above/below C.
diagnostic=[]
for (forest,c),f in tri.query('cut==5 and limit==1 and ref_min>=2').groupby(['forest','third']):
    if set(f.external)!={'inside','outside'}:continue
    pos={**dict(zip(f.A,f.yA)),**dict(zip(f.B,f.yB))}
    low=[s for s in pos if pos[s]<f.yC.iloc[0]]
    assert f.yC.iloc[0] not in pos.values()
    diff=lambda x:f.loc[x,'adjusted'].mean()-f.loc[~x,'adjusted'].mean()
    obs=diff(f.external=='inside')
    vals=[]
    for subset in combinations(sorted(pos),len(low)):
        mask=f.A.isin(subset)^f.B.isin(subset)
        if mask.any() and not mask.all():vals.append(diff(mask))
    diagnostic.append(dict(forest=forest,third=c,inside=(f.external=='inside').sum(),outside=(f.external=='outside').sum(),delta=obs,allocations=len(vals),upper=np.mean(np.array(vals)>=obs-1e-8)))
pd.DataFrame(diagnostic).to_csv(out/'same_third.csv',index=False)
def aggregate(f,label):
    names=set(f.forest1)|set(f.forest2)
    four=['A','B','C','E']
    g=f.groupby(four+['forest1','forest2']).gap_oriented.mean()
    h=g.groupby(level=[0,1,2,3]).mean()
    pair=h.groupby(level=[0,1]).mean()
    if label=='main':pair.to_csv(out/'pairs.csv',float_format='%.9g')
    return dict(test=label,forests=len(names),rows=len(f),quartets=len(h),pairs=len(pair),positive=(pair>0).sum(),mean=pair.mean(),median=pair.median())
base=macro.dropna(subset=['gap_oriented'])
main=base[base.ref_min>=2]
res=[aggregate(main,'main'),aggregate(base,'one_reference'),aggregate(main[main[['nC1','nE1','nC2','nE2']].min(axis=1)>=5],'candidates_ge5'),aggregate(main[main.share_diff.abs()>=10],'share_diff_ge10')]
for name in sorted(set(main.forest1)|set(main.forest2)):
    res.append(aggregate(main[(main.forest1!=name)&(main.forest2!=name)],'omit_evaluation_'+name))
pd.DataFrame(res).to_csv(out/'macro_summary.csv',index=False,float_format='%.9g')
from itertools import product
controls=[]
Y=clean.pivot(index='taxon_key',columns='panel_id',values='y').reindex(t.index)
for v in main.itertuples():
    common=Y[[v.p,v.q]].dropna()
    row=dict(A=v.A,B=v.B,C=v.C,E=v.E,p=v.p,q=v.q,forest1=v.forest1,forest2=v.forest2,gap=v.gap_oriented)
    for label,omit in [('other',set()),('disjoint',{v.A,v.B}),('none_shared',{v.A,v.B,v.C,v.E})]:
        changes=[]
        for a,b in combinations(sorted(set(common.index)-omit),2):
            if {a,b}=={v.A,v.B}:continue
            changes.append((abs(common.loc[a,v.q]-common.loc[b,v.q])-abs(common.loc[a,v.p]-common.loc[b,v.p]))*np.sign(v.share_diff))
        row[label+'_n']=len(changes)
        row[label]=v.gap_oriented-np.mean(changes) if changes else np.nan
    controls.append(row)
control=pd.DataFrame(controls)
control.to_csv(out/'controls.csv',index=False,float_format='%.9g')
checks=[]
for col in ['other','disjoint','none_shared']:
    sub=control.dropna(subset=[col])
    checks.append(aggregate(sub.assign(gap_oriented=sub[col]),col))
    checks.append(aggregate(sub.assign(gap_oriented=sub.gap),col+'_unadjusted'))
for name in sorted(set(main.C)|set(main.E)):
    checks.append(aggregate(main[(main.C!=name)&(main.E!=name)],'omit_candidate_'+name))
checks.append(aggregate(main[~main.forest1.isin(['Amana','Madre_Selva'])&~main.forest2.isin(['Amana','Madre_Selva'])],'omit_both'))
pd.DataFrame(checks).to_csv(out/'checks.csv',index=False,float_format='%.9g')
v=main.groupby(['A','B','C','E','forest1','forest2']).gap_oriented.mean().groupby(level=[0,1,2,3]).mean().reset_index()
v['weight']=1/v.groupby(['A','B']).A.transform('size')/len(v[['A','B']].drop_duplicates())
coeff=(v.gap_oriented*v.weight).groupby([v.C,v.E]).sum().values
assert np.isclose(coeff.sum(),res[0]['mean'])
print('candidate pairs',len(coeff))
if len(coeff)<=20:
    scores=np.array([np.dot(sign,coeff) for sign in product([-1,1],repeat=len(coeff))])
else:
    scores=np.random.default_rng(33).choice([-1,1],(99999,len(coeff)))@coeff
    scores=np.append(scores,coeff.sum())
pd.DataFrame([dict(candidate_pairs=len(coeff),draws=len(scores),lower=np.mean(scores<=coeff.sum()+1e-9),upper=np.mean(scores>=coeff.sum()-1e-9),both=np.mean(abs(scores)>=abs(coeff.sum())-1e-9))]).to_csv(out/'sign.csv',index=False)
# Shared species permutations of independent reference positions.
pool=macro[macro.ref_min>=2].copy().reset_index(drop=True)
pool['pair']=pool.groupby(['A','B']).ngroup()
pool['quartet']=pool.groupby(['A','B','C','E']).ngroup()
pool['block']=pool.groupby(['quartet','forest1','forest2']).ngroup()
def collapse(x,key):
    order=np.argsort(key)
    ix=np.r_[0,np.flatnonzero(np.diff(key[order]))+1]
    denom=np.add.reduceat(np.isfinite(x[:,order]).astype(int),ix,axis=1)
    sums=np.add.reduceat(np.nan_to_num(x[:,order]),ix,axis=1)
    return np.divide(sums,denom,out=np.full_like(sums,np.nan),where=denom>0)
assignments=[]
for (s,r),f in pool.groupby(['forest1','forest2']):
    h=site.drop(index=[r,s]).reindex(columns=t.index)
    ok=np.flatnonzero(h.count().values>=2)
    ids=np.searchsorted(ok,t.index.get_indexer(f[['A','B','C','E']].values.ravel()).reshape(-1,4))
    assignments.append((f.index,ok,ids,h.mean().values[ok]))
rng=np.random.default_rng(3366)
z0=pool.sort_values('block').drop_duplicates('block').quartet.values
z1=pool.sort_values('quartet').drop_duplicates('quartet').pair.values
z2=pool.block.values
oriented=np.sign((pool.nC2*pool.nE1-pool.nC1*pool.nE2).to_numpy())*(pool.gap2-pool.gap1).values
scores=[];sizes=[]
for batch in range(50):
    ranks=rng.random((1000,len(t)))
    if not batch:ranks[0]=np.arange(len(t))
    arr=np.full((1000,len(pool)),np.nan)
    for idx,ok,ids,values in assignments:
        a,b,c,e=values[ranks[:,ok].argsort()][:,ids].transpose(2,0,1)
        lo,hi=np.minimum(a,b),np.maximum(a,b)
        inside=lambda x:(lo<x)&(x<hi)
        outside=lambda x:(lo>x)|(x>hi)
        sign=(inside(c)&outside(e)).astype(int)-(inside(e)&outside(c)).astype(int)
        arr[:,idx]=np.where((sign!=0)&(hi>lo),sign*oriented[idx],np.nan)
    arr[:,(pool.nC2*pool.nE1==pool.nC1*pool.nE2).values]=np.nan
    pairs=collapse(collapse(collapse(arr,z2),z0),z1)
    scores.extend(np.nanmean(pairs,axis=1))
    sizes.extend(np.isfinite(pairs).sum(axis=1))
scores=np.array(scores);sizes=np.array(sizes)
assert np.isclose(scores[0],res[0]['mean']) and sizes[0]==res[0]['pairs']
perm=[]
for name,mask in [('all',np.isfinite(scores)),('same_size',sizes==sizes[0])]:
    y=scores[mask]
    perm.append(dict(selection=name,draws=len(y),mean=y.mean(),lo=np.quantile(y,.025),hi=np.quantile(y,.975),lower=np.mean(y<=scores[0]+1e-8),upper=np.mean(y>=scores[0]-1e-8)))
pd.DataFrame(perm).to_csv(out/'permutation.csv',index=False)
