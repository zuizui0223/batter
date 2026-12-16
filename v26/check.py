"""Second implementation of v26 main split, with post-hoc redundancy checks."""
from pathlib import Path
import base64, io, zipfile
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import spearmanr

out=Path(__file__).resolve().parent
p=out.parent/'prospective'
z=p/'bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
with zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))) as f:
    b=pd.read_csv(f.open('pair_decisions_v09.csv'))
b=b.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and digit_unflagged==1")
b=b[~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])].copy()
b['share']=b.upper_count/(b.upper_count+b.lower_count*b.effort_ratio)
c=pd.read_csv(p/'macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/castillo2020_table1_means.csv',index_col='species').query("flag=='ok'")
con=pd.read_csv(p/'voice_vegetation_validation/inputs/conenna_reported_traits.csv',index_col='species')
x=np.log(pd.DataFrame(dict(FL=c.FL,AR=con['aspect.ratio'],R=c.LD3/c.LD5))).dropna()
b=b[b.taxon_key.isin(x.index)][['panel_id','landscape_id','taxon_key','share']]
b.columns=['panel','forest','taxon','share']
j=b.merge(b,on=['panel','forest']).query('taxon_x < taxon_y').rename(columns={'taxon_x':'a','taxon_y':'b'})
j=j[(j.share_x-j.share_y).abs()>1e-12].copy()
j['obs']=np.sign(j.share_x-j.share_y)
pred=pd.read_csv(out/'predictions.csv').query('case=="FL_AR" and penalty==1')
d=j.merge(pred,on=['panel','forest','a','b'],validate='1:1')
assert len(j)==len(pred)==len(d)==704 and (d.obs==d.y).all()
tax=x.loc[sorted(set(d.a)|set(d.b))]
assert len(tax)==34
m=pd.read_csv(out/'morphology.csv').query('trait=="AR" and adjust=="FL"').iloc[0]
assert np.isclose(m.rho,spearmanr(tax.AR,tax.R).statistic)
D=x.loc[d.a].values-x.loc[d.b].values
G=d[['a','b']].apply(lambda s:s.str.split('_').str[0]).values
y=d.obs.to_numpy()
z=np.zeros((len(d),5))
def solve(Z,t,wt):
    A=-Z[t]*y[t,None]
    def objective(b):
        return wt@np.logaddexp(0,A@b)+.5*(b@b), A.T@(wt*expit(A@b))+b
    res=minimize(objective,np.zeros(A.shape[1]),jac=True,method='BFGS',tol=1e-9)
    assert np.max(np.abs(res.jac))<2e-6
    return res.x
for (forest,ga,gb),idx in d.groupby(['forest',G[:,0],G[:,1]]).indices.items():
    t=(d.forest!=forest).values & ~np.isin(G,[ga,gb]).any(axis=1)
    h=d[t]
    k=tax.loc[sorted(set(h.a)|set(h.b))]
    assert not set(k.index.str.split('_').str[0]) & {ga,gb} and forest not in set(h.forest)
    count=h.groupby('panel').size()
    npanel=h[['forest','panel']].drop_duplicates().groupby('forest').size()
    wt=(1/h.panel.map(count)/h.forest.map(npanel)).values
    A=D/k.std().values
    # Regress the digit ratio on both conventional features using training taxa only.
    u=k.values-k.mean().values
    beta=np.linalg.solve(u[:,:2].T@u[:,:2],u[:,:2].T@u[:,2])
    resid=(D[:,2]-D[:,:2]@beta)/(u[:,2]-u[:,:2]@beta).std(ddof=1)
    models=[A[:,:2],A,A[:,2:],A[:,[0,1,1]],np.column_stack([A[:,:2],resid])]
    for i,H in enumerate(models):
        z[idx,i]=H[idx]@solve(H,t,wt)
max_error=np.max(np.abs(expit(z[:,:3])-expit(d[['base','plus_R','only_R']].values)))
assert max_error<1e-6
ll=-np.logaddexp(0,-z*y[:,None])
def means(s):
    f=s.groupby([d.forest,d.panel]).mean().groupby(level=0).mean()
    g=s.groupby([d.a,d.b,d.forest]).mean().groupby(level=[0,1]).mean()
    return f.mean(),g.mean(),int(sum(f>0)),np.min((f.sum()-f)/(len(f)-1))
rows=[]
for i,label in enumerate(['R','R_only_vs_base','duplicate_AR','R_residual_added'],start=1):
    rows.append([label,*means(pd.Series(ll[:,i]-ll[:,0]))])
s=pd.DataFrame(rows,columns='comparison gain_forest gain_dyad improved_forests min_omit_forest'.split())
ref=pd.read_csv(out/'transfer.csv').query("case=='FL_AR' and penalty==1").set_index('weight')
assert np.allclose(s.iloc[0,1:3].to_numpy(float),ref.loc[['forest','dyad'],'gain'].values,atol=1e-7)
assert np.isclose(means(pd.Series((z[:,1]*y>0).astype(float)))[0],ref.loc['forest','hit_plus_R'])
s.to_csv(out/'controls.csv',index=False)
print('Max probability discrepancy across 3 models x 704 comparisons:',max_error)
print(s.round(5).to_string(index=False))
# Restrict to discordant directions or similar AR. These contrasts are descriptive.
summary=[]
for label,mask in [('all',np.ones(len(d),bool)),('opposite',D[:,1]*D[:,2]<0),
                   ('AR_within5pct',abs(D[:,1])<=np.log(1.05)+1e-12),
                   ('AR5pct_FL10pct',(abs(D[:,1])<=np.log(1.05)+1e-12)&(abs(D[:,0])<=np.log(1.1)+1e-12))]:
    h=d.loc[mask]
    ar,r=[means(pd.Series(.5+.5*np.sign(D[:,i])*y)[mask])[:2] for i in [1,2]]
    summary.append([label,h.forest.nunique(),len(h[['a','b']].drop_duplicates()),len(h),*ar,*r])
st=pd.DataFrame(summary,columns='subset forests dyads records AR_forest AR_dyad R_forest R_dyad'.split())
st.to_csv(out/'matched.csv',index=False)
print(st.round(4).to_string(index=False))
