"""Exploratory cross-landscape acoustic allocation, source-coded relative nominal effort."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
from scipy.special import expit
from scipy.optimize import minimize
out=Path(__file__).resolve().parent;src=Path('database/tables')
T=pd.read_csv(src/'traits.csv.gz').set_index('accepted_key').join(pd.read_csv('analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')[['t3','t5']]).join(pd.read_csv(src/'species.csv.gz').set_index('accepted_key')[['genus','family']])
base=['mass_g'];features=base+['t3','t5','peak_frequency_khz','call_bandwidth_khz']
for c in base+['peak_frequency_khz','call_bandwidth_khz']:T[c]=np.log(T[c].where(T[c]>0))
E=['size_center','forest_center','dispersal_center']
p=pd.read_csv(out/'bat_diet_profiles.csv');p=p[(p['mode']=='strict')&(p.matched_prey>=3)&p.endpoint.isin(E)]
prof=p.pivot(index='accepted_key',columns='endpoint',values='value').dropna().join(T[features+['genus','family']]).dropna()
trains={ep:p[p.endpoint.eq(ep)].set_index('accepted_key').join(T[features+['genus']]).dropna(subset=features+['genus','value']) for ep in E}
raw=pd.read_csv(src/'layer_records.csv.gz',low_memory=False)
sites=['Aargau','Apennines','Bavarian','Belarus_E1','Thayatal']
raw=raw[(raw.tier=='A')&(raw.method=='acoustic')&(raw.primary_representation==1)&raw.landscape_id.isin(sites)&raw.layer.isin(['lower','upper'])].copy()
raw['key']=raw.accepted_key.replace({'eptesicus_serotinus':'cnephaeus_serotinus'})
raw=raw[raw.key.isin(prof.index)]
assert raw.effort_unit.eq('relative_to_lower').all() and raw.effort.gt(0).all() and raw['count'].ge(0).all()
assert not raw.duplicated(['landscape_id','key','layer']).any()
q=raw.pivot(index=['landscape_id','source_id','key'],columns='layer',values=['count','effort'])
q.columns=['_'.join(x) for x in q.columns];q=q.dropna().reset_index()
q['n']=q.count_lower+q.count_upper;q=q[q.n>=5].copy();q['y']=q.count_upper/q.n;q['offset']=np.log(q.effort_upper/q.effort_lower)
q=q.merge(prof.reset_index().rename(columns={'accepted_key':'key'}),on='key',validate='many_to_one')
# Post-fit exploratory taxonomic composition and individual observed-endpoint ablations;
# same rows as initial combined model, no selection.
j=pd.read_csv(out/'matched_prey_audit.csv' if (out/'matched_prey_audit.csv').exists() else out/'matched_prey_audit.csv.gz')
j=j[(j.trait_source=='logghe')&(~j.order_conflict)].drop_duplicates(['accepted_key','study','prey']).copy()
O=['Coleoptera','Diptera','Lepidoptera']
j['broad_order']=j.order.where(j.order.isin(O),'other')
ordc=j.groupby(['accepted_key','study','broad_order']).size().unstack(fill_value=0).reindex(columns=O+['other'],fill_value=0)
ordc=ordc.div(ordc.sum(axis=1),axis=0).groupby('accepted_key').mean()
ordc=ordc[O];ordc.columns=['order_'+x for x in ordc.columns];orders=list(ordc.columns)
q=q.merge(ordc,left_on='key',right_index=True,validate='many_to_one')
q=q.reset_index(drop=True)
q.to_csv(out/'forest_transfer_rows.csv',index=False)
def forecast(key,ep,method,outer=None):
    g=T.loc[key,'genus'];tr=trains[ep];tr=tr[tr.genus.ne(g)]
    if outer is not None:tr=tr[tr.genus.ne(outer)]
    if len(tr)<10:return np.nan
    if method=='mean':return tr.value.mean()
    fs=features if method=='pred' else base
    x=tr[fs].to_numpy(float);y=tr.value.to_numpy();mu=x.mean(0);sd=x.std(0);sd[sd<1e-12]=1;z=(x-mu)/sd
    b=np.linalg.solve(z.T@z+len(z)*np.eye(len(fs)),z.T@(y-y.mean()))
    return float(y.mean()+((T.loc[key,fs].to_numpy(float)-mu)/sd)@b)
def fold(tr,te,fs):
    X=tr[fs].to_numpy(float);Q=te[fs].to_numpy(float)
    mu=X.mean(0);sd=X.std(0);sd[sd<1e-12]=1;X=np.column_stack([np.ones(len(tr)),(X-mu)/sd]);Q=np.column_stack([np.ones(len(te)),(Q-mu)/sd])
    y=tr.y.to_numpy();off=tr.offset.to_numpy();pen=np.ones(X.shape[1]);pen[0]=0
    def f(b):
        lin=X@b+off
        return np.mean(np.logaddexp(0,lin)-y*lin)+.05/2*np.sum(pen*b*b),X.T@(expit(lin)-y)/len(y)+.05*pen*b
    opt=minimize(f,np.zeros(X.shape[1]),method='L-BFGS-B',jac=True,options={'ftol':1e-12,'gtol':1e-8});assert opt.success
    return expit(Q@opt.x+te.offset.to_numpy())
pred=[];audit=[]
for mode in ['forest','forest_genus']:
    groups=q[['landscape_id','genus']].drop_duplicates().itertuples(index=False,name=None) if mode=='forest_genus' else [(forest,None) for forest in sorted(q.landscape_id.unique())]
    for forest,g in groups:
        current=q.copy()
        for method in ['pred','mean','mass']:
            for ep in E:
                values={k:forecast(k,ep,method,g) for k in current.key.unique()}
                current[method+'_'+ep]=current.key.map(values)
        pc=[m+'_'+ep for m in ['pred','mean','mass'] for ep in E]
        te=current.landscape_id.eq(forest);tr=~te
        if g is not None:
            te&=current.genus.eq(g);tr&=current.genus.ne(g)
        ok=current[pc].notna().all(axis=1)
        train=current[tr&ok];test=current[te&ok]
        audit.append({'mode':mode,'forest':forest,'genus':g,'train_rows':len(train),'test_rows':len(test),'raw_test_rows':int(te.sum()),'status':'scored' if len(train)>=10 and len(test)>0 else 'insufficient'})
        if len(train)<10 or len(test)==0:continue
        assert not train.landscape_id.eq(forest).any()
        if g:assert not train.genus.eq(g).any()
        arms={'intercept':[],'direct':features,'observed_only':E,'direct_observed':features+E,
              **{'direct_'+m:features+[m+'_'+ep for ep in E] for m in ['pred','mean','mass']},
              'direct_order':features+orders,'direct_order_observed':features+orders+E,
              **{'direct_observed_'+ep:features+[ep] for ep in E}}
        for md,fs in arms.items():
            prob=fold(train,test,fs)
            data=test[['landscape_id','key','genus','n','y','offset']].copy();data['mode']=mode;data['model']=md;data['prediction']=prob
            data['loss']=-data.y*np.log(prob)-(1-data.y)*np.log1p(-prob);pred.append(data)
pd.DataFrame(audit).to_csv(out/'forest_transfer_fold_audit.csv',index=False)
p=pd.concat(pred,ignore_index=True);p.to_csv(out/'forest_transfer_predictions.csv',index=False)
s=p.groupby(['mode','model','landscape_id']).loss.mean().unstack('model');s.reset_index().to_csv(out/'forest_transfer_scores.csv',index=False)
r=[]
for mode,v in s.groupby(level=0):
    for b,m in [('intercept','direct'),('direct','direct_observed'),('direct','direct_pred'),('direct_mean','direct_pred'),('direct_mass','direct_pred'),('intercept','observed_only'),('direct','direct_order'),('direct_order','direct_order_observed'),('direct','direct_observed_size_center'),('direct','direct_observed_forest_center'),('direct','direct_observed_dispersal_center')]:
        gg=v[b]-v[m];loo=(gg.sum()-gg)/(len(gg)-1);r.append({'mode':mode,'base':b,'test':m,'forests':len(gg),'mean_gain':gg.mean(),'wins':(gg>0).sum(),'delete_forest_min':loo.min(),'delete_forest_max':loo.max()})
pd.DataFrame(r).to_csv(out/'forest_transfer_gains.csv',index=False)
print('base support',len(q),q.key.nunique(),q.landscape_id.nunique(),'nominal total',q.n.sum())
print(q.groupby('landscape_id').key.nunique().to_string())
print(p.groupby('mode').agg(rows=('key','size'),species=('key','nunique'),forests=('landscape_id','nunique')).to_string())
print(pd.DataFrame(r).to_string(index=False))
