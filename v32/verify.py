from pathlib import Path
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
d=pd.read_csv(out/'candidates.csv')
s=pd.read_csv(out/'results.csv')
assert (d.A!=d.third).all() and (d.B!=d.third).all()
assert d.groupby(['forest','cut','limit','p','q','A','B']).third.nunique().eq(3).all()
assert d.loc[d.n1.isna()|d.n2.isna(),'switch'].isna().all()
for row in s.itertuples():
    x=d[(d.forest==row.forest)&(d.cut==row.cut)&(d.limit==row.limit)]
    y=x[x.change.notna()]
    assert len(y[['A','B','third']].drop_duplicates())==row.triads
    for a in y.itertuples():
        u=x[(x.p==a.p)&(x.q==a.q)].drop_duplicates(['A','B'])
        diff=u.second-u['first']
        sign=int(a.n2>=a.limit)-int(a.n1>=a.limit)
        assert sign==a.switch and np.isclose(a.change,sign*(a.second-a.first))
        for value,keep in [(a.adjusted,(u.A!=a.A)|(u.B!=a.B)),(a.disjoint,~u.A.isin([a.A,a.B])&~u.B.isin([a.A,a.B]))]:
            assert np.isclose(value,a.change-sign*diff[keep].mean(),atol=1e-7,equal_nan=True)
a=d[(d.forest=='Amana')&(d.cut>=5)&d.change.notna()]
old=pd.read_csv(out.parent/'v31/individual.csv')
old=old[old.q!='tf_wet']
keys=['cut','limit','p','q','A','B','third','n1','n2']
join=a.merge(old,on=keys,validate='1:1')
assert len(a)==len(old)==len(join) and np.allclose(join.change,join.gap_detected_minus_other)
m=d[(d.forest=='Madre_Selva')&(d.cut==5)&(d.limit==1)]
sw=m[m.change.notna()]
assert len(sw)==17 and (sw.switch==1).sum()==16
assert np.isclose(abs(39/(39+41*1.5)-0)*100,d.query("forest=='Madre_Selva' and cut==4 and limit==1 and A=='artibeus_planirostris' and B=='phyllostomus_elongatus' and third=='tonatia_saurophila'")['first'].item())
rows=[]
for (forest,p,q),g in d[(d.cut==5)&(d.limit==1)].groupby(['forest','p','q']):
    base=g.drop_duplicates(['A','B']).set_index(['A','B'])
    for k,f in g[g.change.notna()].groupby('third'):
        assert f.switch.nunique()==1
        pool=base.loc[[k not in key for key in base.index]]
        far=pool.drop(index=f.set_index(['A','B']).index)
        if len(far):
            ref=(far.second-far['first']).mean()*f.switch.iloc[0]
            rows.append(dict(forest=forest,p=p,q=q,third=k,near=len(f),other=len(far),near_change=f.change.mean(),other_change=ref,difference=f.change.mean()-ref))
res=pd.DataFrame(rows)
res.to_csv(out/'specificity.csv',index=False,float_format='%.9g')
print(res.groupby(['forest','third']).difference.mean().groupby(level=0).mean())
print('PASS',len(join),'v31 records. All controls checked.')
