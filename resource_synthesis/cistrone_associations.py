"""Plot-level association, no predictive success threshold, no pass-level inference."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
p=Path(__file__).resolve().parent
b=pd.read_csv(p/'cistrone_bat_native.csv')
s=pd.read_csv(p/'cistrone_stratum.csv')
g=b.pivot(index=['plot','taxon_original'],columns='layer',values='count')
v=s.pivot(index='plot',columns='layer',values=['moth','diptera','all_insect','open_percent'])
rng=np.random.default_rng(20261220)
allout=[];records=[]
for label,other in [('primary','Pipistrellus pipistrellus'),('secondary','Myotis cf mystacinus')]:
    q=g.xs('Barbastella barbastellus',level='taxon_original').join(g.xs(other,level='taxon_original'),lsuffix='_B',rsuffix='_P')
    for minimum in [1,3]:
        for pseudocount in [.25,.5,1.]:
            r=q[(q.ground_B+q.canopy_B>=minimum)&(q.ground_P+q.canopy_P>=minimum)&(q.canopy_B+q.canopy_P>0)&(q.ground_B+q.ground_P>0)].copy()
            r['delta_bat']=np.log((r.canopy_B+pseudocount)/(r.ground_B+pseudocount))-np.log((r.canopy_P+pseudocount)/(r.ground_P+pseudocount))
            r['prey_contrast']=np.log((v['moth'].canopy+pseudocount)/(v['moth'].ground+pseudocount))-np.log((v['diptera'].canopy+pseudocount)/(v['diptera'].ground+pseudocount))
            r['total_prey_contrast']=np.log((v['all_insect'].canopy+pseudocount)/(v['all_insect'].ground+pseudocount))
            r['openness_difference']=v['open_percent'].canopy-v['open_percent'].ground
            r['label']=label;r['minimum']=minimum;r['pseudocount']=pseudocount
            records.append(r.reset_index())
            for col in ['prey_contrast','total_prey_contrast','openness_difference']:
                x,y=r[col].values,r.delta_bat.values;n=len(r)
                rho=spearmanr(x,y).statistic
                # nonparametric plot bootstrap; not a forest-level interval.
                def rankrow(x):
                    from scipy.stats import rankdata
                    a=rankdata(x,axis=1);return a-a.mean(axis=1,keepdims=True)
                ix=rng.integers(n,size=(5000,n));xr=rankrow(x[ix]);yr=rankrow(y[ix])
                den=np.sqrt((xr*xr).sum(1)*(yr*yr).sum(1));valid=den>0
                boot=((xr*yr).sum(1)[valid]/den[valid])
                # conditional association via standardized OLS adjusted for two measured covariates
                # only for primary prey contrast, n>=10, plot bootstrap preserving observation unit.
                beta=lo=hi=np.nan
                if col=='prey_contrast' and n>=10:
                    X=r[[col,'total_prey_contrast','openness_difference']].values
                    X=(X-X.mean(0))/X.std(0,ddof=1); X=np.column_stack([np.ones(n),X])
                    beta=np.linalg.lstsq(X,y,rcond=None)[0][1]
                    be=[]
                    for i in ix:
                        if np.linalg.matrix_rank(X[i])==4:be.append(np.linalg.lstsq(X[i],y[i],rcond=None)[0][1])
                    lo,hi=np.quantile(be,[.025,.975])
                allout.append(dict(contrast=label,minimum=minimum,pseudocount=pseudocount,predictor=col,plots=n,rho=rho,boot_lo=np.quantile(boot,.025),boot_hi=np.quantile(boot,.975),adjusted_beta=beta,adjusted_lo=lo,adjusted_hi=hi,bootstrap_valid=len(boot)))
pd.concat(records).to_csv(p/'cistrone_plot_contrasts.csv',index=False)
o=pd.DataFrame(allout);o.to_csv(p/'cistrone_associations.csv',index=False)
print(o[(o.minimum==1)&(o.pseudocount==.5)].round(3).to_string(index=False))
print(o[o.predictor.eq('prey_contrast')][['contrast','minimum','pseudocount','plots','rho','boot_lo','boot_hi']].round(3).to_string(index=False))
