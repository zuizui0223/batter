"""Post-fit robustness diagnostic, no selection for local forecast."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import softmax
out=Path(__file__).resolve().parent
code=pd.read_csv(out/'afrobat_order_codes.csv').set_index('accepted_key')
cols=list(code.columns)
t=pd.read_csv('database/tables/traits.csv.gz').set_index('accepted_key')
d=pd.read_csv('analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')
s=pd.read_csv('database/tables/species.csv.gz').set_index('accepted_key')
x=t[['mass_g']].join(d[['t3','t5']]).join(s[['family','genus']]).join(code,how='inner').dropna()
x=x[x.mass_g>0].copy();x['mass_g']=np.log(x.mass_g)
def model(A,B,Q): 
    m=A.mean(axis=0);sd=A.std(axis=0);sd[sd<1e-12]=1
    z=(A-m)/sd;zq=(Q-m)/sd;by=B.mean(axis=0)
    return softmax(by+zq@np.linalg.solve(z.T@z+len(z)*np.eye(z.shape[1]),z.T@(B-by)),axis=1)
pred=[]
for gcol in ['genus','family']:
 for eps in [.1,.5,1.]:
    Y=x[cols]+eps;Y=Y.div(Y.sum(axis=1),axis=0);log=np.log(Y);C=log.sub(log.mean(axis=1),axis=0)
    for g in sorted(x[gcol].unique()):
        test=x[gcol].eq(g);train=~test
        # A small family may leave <10 training species: preserve explicit OOD limitation.
        if train.sum()<10:continue
        models={'mean':np.repeat(Y[train].mean(axis=0).to_numpy()[None,:],test.sum(),axis=0)}
        for k,fs in {'mass':['mass_g'],'mass_DIII':['mass_g','t3'],'mass_DV':['mass_g','t5'],'joint':['mass_g','t3','t5']}.items():
            models[k]=model(x.loc[train,fs].to_numpy(),C[train].to_numpy(),x.loc[test,fs].to_numpy())
        for k,pp in models.items():
            ll=-(Y[test].to_numpy()*np.log(pp)).sum(axis=1)
            for bat,loss in zip(x.index[test],ll):pred.append({'group':gcol,'held':g,'epsilon':eps,'bat':bat,'model':k,'loss':loss,'train_n':int(train.sum())})
p=pd.DataFrame(pred);p.to_csv(out/'digit_sensitivity_predictions.csv',index=False)
r=[]
for (group,eps),v in p.groupby(['group','epsilon']):
    w=v.pivot(index=['bat','held'],columns='model',values='loss').reset_index()
    for a,b in [('mean','joint'),('mass','joint'),('mass','mass_DIII'),('mass','mass_DV'),('mass_DIII','joint'),('mass_DV','joint')]:
        gain=w[a]-w[b];gg=w.assign(gain=gain).groupby('held').gain.mean()
        loo=(gg.sum()-gg)/(len(gg)-1) if len(gg)>1 else pd.Series([np.nan])
        r.append({'group':group,'epsilon':eps,'base':a,'test':b,'species':len(w),'groups':len(gg),'mean_gain':gain.mean(),'group_mean_gain':gg.mean(),'group_wins':int((gg>0).sum()),'group_loo_min':loo.min(),'group_loo_max':loo.max()})
pd.DataFrame(r).to_csv(out/'digit_sensitivity_gains.csv',index=False)
print('family sizes',x.family.value_counts().to_dict())
print(pd.DataFrame(r).to_string(index=False))
