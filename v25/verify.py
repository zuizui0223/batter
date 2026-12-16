"""Independent arithmetic replay for primary rank and pooled panel comparisons."""
from pathlib import Path
import pandas as pd,numpy as np,zipfile,io,base64
from itertools import combinations
from scipy.optimize import minimize
from scipy.special import expit
o=Path(__file__).resolve().parent
z=o.parent/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))).open('pair_decisions_v09.csv'))
data=pd.read_csv(o.parent/'v23/records_main.csv')
t=a.query("joint_JDF==1 and digit_unflagged==1 and diet_complete==1").groupby('taxon_key').first()
x=np.log(t[['LD3','LD5']].div(t.FL,axis=0))
d=data[data.taxon_key.isin(t.index)]
g=[]
for f,w in d.groupby('landscape_id'):
    s=w.set_index('taxon_key').y
    for i,j in combinations(sorted(s.index),2):
        if abs(s[i]-s[j])>1e-10:g.append([i,j,f,float(s[i]>s[j])])
h=pd.DataFrame(g,columns=['a','b','forest','sign'])
pred=pd.read_csv(o/'predictions.csv').query('case=="main" and task=="direction"')
assert len(pred)==153
X=x.loc[h.a].values-x.loc[h.b].values
ans=[]
for row in pred.itertuples():
    banned={row.a.split('_')[0],row.b.split('_')[0]}
    keep=(h.forest!=row.forest)&~h.a.str.split('_').str[0].isin(banned)&~h.b.str.split('_').str[0].isin(banned)
    sd=x.loc[sorted(set(h.a[keep])|set(h.b[keep]))].std().values
    w=1/h[keep].groupby('forest').a.transform('size').values
    A=X[keep]/sd*(1-2*h.sign.values[keep,None])
    def loss(b):return w@np.logaddexp(0,A@b)+b@b/2,A.T@(w*expit(A@b))+b
    opt=minimize(loss,[0.,0.],jac=True,method='BFGS',tol=1e-9)
    v=expit(((x.loc[row.a]-x.loc[row.b]).values/sd)@opt.x)
    ans.append(abs(v-row.D))
assert max(ans)<1e-6
# Use independent v24 results to check the test set and stability pair count.
q=pd.read_csv(o.parent/'v24/heldout.csv')
q=q[q.a.isin(t.index)&q.b.isin(t.index)].copy()
key=['a','b','forest']
q=q.merge(pred,on=key,suffixes=['_v24','_v25'],validate='1:1')
assert len(q)==153 and (q.observed_v25==(q.observed_v24>0)).all()
q['concordant']=((t.LD3/t.LD5).loc[q.a].values-(t.LD3/t.LD5).loc[q.b].values)*q.observed_v24>0
ref=pd.read_csv(o/'ratio.csv').iloc[0]
assert np.isclose(q.groupby('forest').concordant.mean().mean(),ref.equal_forest)
assert np.isclose(q.groupby(['a','b']).concordant.mean().mean(),ref.equal_dyad)
r=q.groupby(['a','b']).observed_v25.agg(['size','sum']).query('size>=3')
v=1-2*r['sum']*(r['size']-r['sum'])/(r['size']*(r['size']-1))
assert np.allclose(v,pd.read_csv(o/'concordance.csv').set_index(['a','b']).loc[v.index,'observed'])
c=pd.read_csv(o.parent/'prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/castillo2020_table1_means.csv').query("flag=='ok'")
b=a.query("method=='capture' and digit_unflagged==1 and count_total>=5 and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0").merge(c[['species','LD3','LD5']].rename(columns={'LD3':'l3','LD5':'l5'}),left_on='taxon_key',right_on='species')
b=b[~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])]
b['freq']=b.upper_count/b.count_total;b['bone']=b.l3/b.l5
j=b[['species','panel_id','landscape_id','freq','bone']].merge(b[['species','panel_id','freq','bone']],on='panel_id').query('species_x<species_y and freq_x!=freq_y')
j['hit']=.5+.5*np.sign((j.freq_x-j.freq_y)*(j.bone_x-j.bone_y))
aggregate=j.groupby(['landscape_id','panel_id']).hit.mean().groupby(level=0).mean().mean()
assert len(j)==769 and np.isclose(aggregate,pd.read_csv(o/'expanded.csv').iloc[0].equal_forest)
print(f'Verified {len(pred)} logistic probabilities with max error {max(ans):.2g}, {len(v)} concordances and {len(j)} panel comparisons.')
