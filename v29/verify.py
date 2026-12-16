"""Independent checks from input counts and the archived v27 results."""
from samples import *
from itertools import combinations,permutations
from math import comb
import hashlib
def read(name):return pd.read_csv(root/(name+'.csv'))
s=read('summary')
part=read('partition')
c=read('conditional')
prev=pd.read_csv(root.parent/'v27/results/season_signed.csv')
for site,make in [('Amana',amana),('Tai',tai)]:
    for cut in [5,10]:
        d,r=make(cut)
        for mode,(r1,r2) in [('effort',r),('raw',(1,1))]:
            v=s.loc[(s.site==site)&(s.cut==cut)&(s['mode']==mode)].iloc[0]
            rec=[]
            def probs(n,u,k,f):
                return [(100*h/(h+f*(k-h)),comb(u,h)*comb(n-u,k-h)/comb(n,k))
                        for h in range(max(0,k-n+u),min(u,k)+1)]
            for i,j in combinations(d.itertuples(),2):
                def compare(col0,col1,f):
                    n,u=getattr(i,col0),getattr(i,col1)
                    m,v=getattr(j,col0),getattr(j,col1)
                    a=100*(u/f)/(u/f+n-u);b=100*(v/f)/(v/f+m-v)
                    e=sum(p*q*abs(x-y) for x,p in probs(n,u,min(i.n,i.m),f)
                          for y,q in probs(m,v,min(j.n,j.m),f))
                    return abs(a-b),e
                rec.append([*compare('n','u',r1),*compare('m','v',r2)])
            assert np.allclose(np.mean(rec,axis=0),[v.width1,v.matched_n_width1,v.width2,v.matched_n_width2])
            if mode=='effort':
                h=part.query('site==@site and cut==@cut')
                assert h.pairs.sum()==v.pairs and np.isclose(h.contribution.sum(),v.delta)
                check=c.query("site==@site and cut==@cut and term=='width1_minus_width2'")
                assert np.allclose(check.obs,v.delta)
                if site=='Amana':
                    for k in check.itertuples():
                        old=prev.query('threshold==@cut and effort_ratio==.3 and rho==@k.rho').iloc[0]
                        assert np.allclose([old.low_minus_high,old.double_tail],[k.obs,k.two],atol=1e-8)
                else:
                    # Independent weighted enumeration reference from Table 1.
                    assert check.tables.iloc[0]=={5:14720,10:1087}[cut]
                    assert abs(check[check.rho==0].two.iloc[0]-{5:.1996,10:.00455}[cut])<.0001
d,r=amana()
t=pd.read_csv(root.parent/'v27/results/repeat_species.csv').query("kind=='season' and threshold==5").set_index('taxon').loc[d.index]
assert np.allclose(t.y_p,metrics(d,r)[0]) and np.allclose(t.y_q,metrics(d,r)[1])
a=read('alignment')
for what in ['ratio','outside']:
    x=d[what].dropna()
    # Dot product with signed rank weights equals the mean signed pairwise difference.
    contrast=(t.y_p-t.y_q).loc[x.index].to_numpy()
    coeff=(2*x.rank().values-len(x)-1)/comb(len(x),2)
    val=coeff@contrast
    null=np.array(list(permutations(coeff)))@contrast
    row=a.query("cut==5 and mode=='effort' and which==@what").iloc[0]
    assert np.allclose([val,(null>=val-1e-9).mean()],[row.delta,row.p_upper])
f=d.fruit.dropna()
def change(keys):
    b=t.loc[list(keys)]
    return np.mean([abs(h.y_p-l.y_p)-abs(h.y_q-l.y_q) for h,l in combinations(b.itertuples(),2)])
obs=change(f.index[f>=70])
assert sum(change(keys)>=obs-1e-9 for keys in combinations(f.index,6))==7
assert np.isclose(read('diet').iloc[0].shrink,obs)
print('Verified rarefaction, shared ranks, both time contrasts, 28 food labels and 40,320 rank permutations per ordering.')
pa=read('partners').query("cut==5 and mode=='effort' and group=='all'").iloc[0]
assert pa.anchors==pa.units==6 and pa.assignments==40320
assert np.allclose([pa.diff_low,pa.diff_high,pa.contrast],[-7.953,11.443,-19.397],atol=.001)
assert read('partner_support').query("group=='two_vouchers' and cut==5").n_directions.sum()==0
for rec in c[c.rho==0].itertuples():
    if rec.term=='same_order_contribution':
        same=part.query("site==@rec.site and cut==@rec.cut and status=='same'").iloc[0]
        assert np.isclose(rec.obs,same.contribution)
    if rec.term=='gap_logodds_0.5':
        v=read('logodds').query("site==@rec.site and cut==@rec.cut and add==.5").iloc[0]
        assert np.isclose(rec.obs,v.delta)
print('Verified partner support, rank decomposition and log-odds reconstructions.')
