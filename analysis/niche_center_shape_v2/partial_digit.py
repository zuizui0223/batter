from pathlib import Path
import runpy
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent
g=runpy.run_path(str(O/'run.py'))
d=g['d'];prune=g['prune'];fit=g['fit'];P=g['P'];R=g['R'];F=g['F']
a=pd.read_csv(R/'database/tables/trait_values.csv.gz',low_memory=False)
t=pd.read_csv(P/'direct_traits.csv').set_index('accepted_key')
s=pd.read_csv(R/'database/tables/species.csv.gz').set_index('accepted_key')
scale=pd.read_csv(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0)
q=a[a.source.eq('Rubio 2014, annex 1')&a.trait.isin(['digit3_without_last_phalanx_mm','digit5_mm'])].copy()
assert not q.duplicated(['accepted_key','trait']).any()
q=q.pivot(index='accepted_key',columns='trait',values='value').dropna().join(t[['finger']]).join(s[['genus','family']])
q['partial']=q.digit3_without_last_phalanx_mm/q.digit5_mm
q['correction']=np.log(q.finger/q.partial)
tr=q.dropna(subset=['correction'])
for k,r in tr.iterrows():
    train=tr[tr.genus!=r.genus]
    q.loc[k,'cv_pred']=r.partial*np.exp(train.correction.mean())
    q.loc[k,'cv_error_log']=np.log(r.finger/q.loc[k,'cv_pred'])
q.loc[q.finger.isna(),'calibrated_full_ratio']=q.partial*np.exp(tr.correction.mean())
q.to_csv(O/'partial_digit_calibration.csv')
print('n',len(tr),'factor',np.exp(tr.correction.mean()),'raw rmse',np.sqrt((tr.correction**2).mean()),'cv rmse',np.sqrt((q.cv_error_log**2).mean()))
rng=np.random.default_rng(20261226);res=q.cv_error_log.dropna().to_numpy();res-=res.mean()
cols=[c+'_env' for c in F];ys=['center','width','spread'];out=[];cov=[]
for i in range(100):
    z=d[d.method=='capture'].copy()
    for k,r in q[q.finger.isna()].iterrows():
        f=(np.log(r.calibrated_full_ratio)+rng.choice(res)-scale.loc['finger','mean_log'])/scale.loc['finger','sd_log']
        z.loc[z.key.eq(k)&z.finger.isna(),'finger']=f
    z['finger_env']=z.finger*z.upper30_z
    a=prune(z,cols,ys)
    if i==0:cov.append([len(a),a.forest.nunique(),a.key.nunique(),'|'.join(sorted(a.key.unique()))])
    for y in ys:
        b=fit(a,y,cols)
        if b is not None:
            for c,v in zip(cols,b[0]):out.append([i,y,c,v])
pd.DataFrame(cov,columns=['rows','forests','species','keys']).to_csv(O/'partial_digit_coverage.csv',index=False)
a=pd.DataFrame(out,columns=['draw','outcome','term','beta'])
a.groupby(['outcome','term']).beta.agg(n='count',median='median',q025=lambda x:x.quantile(.025),q975=lambda x:x.quantile(.975)).reset_index().to_csv(O/'partial_digit_effects.csv',index=False)
