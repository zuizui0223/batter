from run import *
from scipy.stats import nchypergeom_fisher
def read(k):return pd.read_csv(out/(k+'.csv'))
a=read('comparisons')
P=raw[raw.panel_id.isin(set(a.p)|set(a.q))].set_index(['panel_id','taxon_key'])
for r in a.itertuples():
    x,y=P.loc[(r.p,r.species),:],P.loc[(r.q,r.species),:]
    n,m,s=int(x.count_total),int(y.count_total),int(x.upper_count+y.upper_count)
    i=np.arange(max(0,s-m),min(n,s)+1)
    w=nchypergeom_fisher.pmf(i,n+m,s,n,x.effort_ratio/y.effort_ratio)
    assert np.isclose(w.sum(),1)
    u=100*i/(i+(n-i)*x.effort_ratio)
    v=100*(s-i)/(s-i+(m-s+i)*y.effort_ratio)
    assert np.isclose(w@abs(u-v),r.noise,atol=1e-7)
    if r.refs:
        src=clean if r.method=='capture' else ac
        g=src[(src.taxon_key==r.species)&~src.landscape_id.isin([r.f1,r.f2])]
        avg=(100*g.upper_count/(g.upper_count+g.lower_count*g.effort_ratio)).groupby(g.landscape_id).mean()
        assert len(avg)==r.refs and np.isclose(avg.mean(),r.ref)
f=a.query("method=='capture' and refs>=2 and side!='unassigned'")
assert f.species.nunique()==20
h=f.groupby(['species','side','f1','f2']).excess.mean().reset_index()
h['weight']=1/h.groupby('species').species.transform('size')
delta=sum(sign*np.average(x.excess,weights=x.weight) for side,sign in [('upper',1),('lower',-1)] for x in [h[h.side==side]])
assert np.isclose(delta,read('robustness').query("cut==5 and minimum==2 and sample=='main'").delta.item())
pred=read('predictions')
for r in read('wing').query("omit=='none'").itertuples():
    g=pred[(pred.cut==r.cut)&(pred.method==r.method)&(pred.key==r.key)&(pred.control==r.control)]
    assert len(g)==r.species and np.isclose(np.sqrt(((g.obs-g.plus)**2).mean()),r.rmse1)
    if not r.control:
        for genus,test in g.groupby('genus'):
            tr=g[g.genus!=genus]
            assert np.allclose(np.polyval(np.polyfit(np.log(tr.trait),tr.obs,1),np.log(test.trait)),test.plus,atol=1e-6)
assert read('split_species').groupby('cut').size().tolist()==[50,31]
print('PASS',len(a),'conditional expectations, reference forests, weights, prediction errors and held-out genera')
