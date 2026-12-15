"""Run from batter root at 29d5ae5a with Python, numpy, pandas and scipy."""
import pandas as pd, numpy as np, json
from pathlib import Path
from scipy.special import expit
from scipy.optimize import minimize
out=Path(__file__).parent
p=Path('prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript')
q=p/'all_pair_layer_transfer'
d=pd.read_csv(q/'field_inventory.csv').query("method=='acoustic' and records>=5 and effort_ratio>0").copy()
assert len(d)==78 and (d.low+d.high==d.records).all() and not d.duplicated(['forest','species']).any()
d['genus']=d.species.str.split('_').str[0]
j=pd.DataFrame(json.load(open(q/'wing_convergence/JDF29_INPUT_20261205.json'))['traits'])
t=pd.read_csv(p/'traits.csv')
diet=['det_fruit','det_nect','det_seed','det_plantother']
a=d.merge(t[['species']+diet+['analysis_mass_g','AR','PF']],on='species',validate='m:1')
exact=a[a.species.isin(j.species)]
assert len(exact)==15 and exact[diet].eq(0).all().all()
reduced=a.dropna(subset=diet+['analysis_mass_g','AR','PF'])
assert reduced[diet].eq(0).all().all()
gates=[]; results=[]
for label,df in [('JDF',exact),('reduced',reduced),('reduced_no_Nouragues',reduced.query("forest!='Nouragues'"))]:
 for f,te in df.groupby('forest'):
    tr=df[(df.forest!=f)&~df.genus.isin(te.genus)]
    n=[len(te),tr.forest.nunique(),tr.species.nunique(),tr.genus.nunique()]
    ok=all(x>=y for x,y in zip(n,[2,5,8,5]))
    gates.append([label,f,*n,ok])
    if not ok or label=='JDF':continue
    # Exploratory ridge fractional logistic model. Unit weight per species-forest.
    for name,cols in dict(base=[],W=['analysis_mass_g','AR'],A=['PF'],WA=['analysis_mass_g','AR','PF']).items():
        u=np.log(tr.drop_duplicates('species')[cols])
        assert (u.std()>0).all()
        def design(b):return np.column_stack([np.ones(len(b)),((np.log(b[cols])-u.mean())/u.std()).values])
        X=design(tr); y=(tr.high/tr.records).values
        for penalty in [.1,1,10]:
            def loss(b):
                z=X@b+np.log(tr.effort_ratio.values)
                return (np.logaddexp(0,z)-y*z).sum()+penalty*(b[1:]@b[1:])/2,X.T@(expit(z)-y)+penalty*np.r_[0,b[1:]]
            fit=minimize(loss,np.zeros(X.shape[1]),jac=True)
            assert fit.success
            z=design(te)@fit.x+np.log(te.effort_ratio.values)
            obs=(te.high/te.records).values
            results.append([label,f,name,penalty,np.mean(obs*z-np.logaddexp(0,z)),100*np.mean(abs(obs-expit(z)))])
g=pd.DataFrame(gates,columns=['set','forest','test_n','train_forests','train_species','train_genera','pass_counts'])
print(g.head(12));g.to_csv(out/'support.csv',index=False)
r=pd.DataFrame(results,columns=['set','forest','model','penalty','logscore','MAEpp'])
r.to_csv(out/'acoustic.csv',index=False)
print(r.groupby(['set','penalty','model'])[['logscore','MAEpp']].mean().round(4).head(12))
s=pd.read_csv('prospective/bat_vertical_db/consolidation/v15/readback/per_landscape_scores.csv').query("target_group=='all_forests' and mode=='leave_landscape_and_panel_genera'")
rows=[]
for scenario,b in s.groupby('scenario_id'):
 for metric,k in [('log_predictive_density',1),('absolute_fraction_error',-100)]:
    h=b.pivot(index='landscape_id',columns='model',values=metric)*k
    assert len(h)==11 and h.notna().all().all()
    for m,c in [('DW','DA'),('TD','D')]:
        x=(h[m]-h[c]).values
        ci=np.quantile(np.random.default_rng(20261216).choice(x,(50000,len(x))).mean(1),[.025,.975])
        rows.append([scenario,metric,m+'-'+c,x.mean(),*ci,sum(x>0)])
b=pd.DataFrame(rows,columns=['scenario','metric','comparison','gain','lo','hi','wins'])
b.to_csv(out/'capture.csv',index=False);print(b.to_string(index=False))
