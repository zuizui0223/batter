"""Frozen independent ecological bridge, not a vertical clearance validation."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
OUT=Path('biological_bridge_test_output');OUT.mkdir(exist_ok=True)
R={'status':'START','limits':['Recorded conditional SRE/LRE composition, not flight-space availability or true abundance.','Three regions are not a large independent population.','Solar source schema audit only, no directional response scored.'],'hedgerow':{},'solar':{}}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('BIOLOGICAL_TEST '+json.dumps(R,allow_nan=False),flush=True)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def need_file(name,pin):
    p=Path('prior')/name;assert sha(p)==pin,name
    return pd.read_csv(p,sep=';',low_memory=False)
def numeric(s):
    return pd.to_numeric(s.astype(str).str.replace(',','.',regex=False),errors='raise')
def solar():
    d=need_file('solar.csv','5425b39d4c36184567ec22b38a871ee27a7cf02834e021de4da82f6d0f065cdf')
    assert len(d)==15346
    s=R['solar']
    s['site_treatment_counts']=[{'site_code':str(a),'type':str(b),'rows':int(len(q)),'trajectory_ids':int(q.Trajectory_identifier.nunique())} for (a,b),q in d.groupby(['id_site','typeSite'],sort=True)]
    s['guild_labels']=sorted(map(str,d.guild.unique()));s['taxon_labels']=sorted(map(str,d.Species_corrected.unique()))
    s['time_examples']=sorted(map(str,d.time.unique()))[:8]
    s['date_formats']=sorted(map(str,d.date.unique()))[:12]
    keys=['id_site','typeSite','date','Trajectory_identifier']
    q=d.groupby(keys,sort=False)
    s['trajectory_group_count']=q.ngroups
    s['mixed_taxon_trajectories']=int((q.Species_corrected.nunique()>1).sum())
    s['mixed_guild_trajectories']=int((q.guild.nunique()>1).sum())
    s['same_time_repeated_rows_within_trajectory']=int(d.duplicated(keys+['time']).sum())
    s['group_size_quantiles']=q.size().quantile([0,.25,.5,.75,1]).to_dict()
    s['numeric_schema']={}
    for k in ['x (m)','y (m)','z (m)','-dx (m)','+dx (m)','-dy (m)','+dy (m)','-dz (m)','+dz (m)','Imprecision']:
        x=pd.to_numeric(d[k].astype(str).str.replace(',','.',regex=False),errors='coerce')
        good=np.isfinite(x)
        s['numeric_schema'][k]={'finite':int(good.sum()),'negative':int((x<0).sum()),'zero':int((x==0).sum()),'positive':int((x>0).sum())}
    s['status']='PAIRING_AND_NUMERIC_SCHEMA_AUDITED'
def weights(d,train_equal_region=True):
    n=d.groupby(['study_region','hedgerow_ID']).hedgerow_ID.transform('size').to_numpy(float)
    w=1/n
    if train_equal_region:
        for reg in d.study_region.unique():
            m=d.study_region.eq(reg).to_numpy()
            w[m]/=w[m].sum()
    return w/w.sum()
def design(d):
    cat=['height','width','foliage_density','woody_plant_diversity','trimming_method','device_type']
    expected={'height':3,'width':2,'foliage_density':2,'woody_plant_diversity':2,'trimming_method':3,'device_type':2}
    for k in cat:assert d[k].nunique()==expected[k],k
    x=pd.get_dummies(d[cat],prefix=cat,drop_first=True,dtype=float)
    numeric_cols=['recording_duration','night_length','julian_day','min_temperature','cumulated_rainfall','mean_wind_speed','crop_cover_1000m','grassland_cover_1000m','forest_cover_1000m','hedgerow_density_1000m','river_density_1000m']
    for k in numeric_cols:x[k]=pd.to_numeric(d[k])
    for k in ['dist_nearest_forest_m','dist_nearest_water_point_m']:
        a=pd.to_numeric(d[k]);assert (a>=0).all()
        x['log1p_'+k]=np.log1p(a)
    assert set(d.connectivity.unique())=={0,1,2}
    x['connectivity']=d.connectivity.astype(float)
    a=x.to_numpy(float);assert np.isfinite(a).all()
    return a,list(x.columns)
def fit(x,y,w,xt,pen,kind,off=None,offt=None):
    mu=w@x
    sd=np.sqrt(w@((x-mu)**2))
    use=sd>1e-10
    a=np.column_stack([np.ones(len(x)),(x[:,use]-mu[use])/sd[use]])
    at=np.column_stack([np.ones(len(xt)),(xt[:,use]-mu[use])/sd[use]])
    if off is None:off=np.zeros(len(x))
    if offt is None:offt=np.zeros(len(xt))
    def f(b):
        eta=a@b+off
        if kind=='binomial':
            l=np.logaddexp(0,eta)-y*eta;g=expit(eta)-y
        else:
            # Safe optimizer guard: if extreme candidate, use a finite high penalty.
            if np.max(eta)>600:return 1e260,np.ones(len(b))*1e250
            rate=np.exp(eta);l=rate-y*eta;g=rate-y
        loss=float(w@l+pen/2*np.dot(b[1:],b[1:]))
        grad=a.T@(w*g);grad[1:]+=pen*b[1:]
        return loss,grad
    b=np.zeros(a.shape[1])
    if kind=='poisson':b[0]=np.log(max((w@y)/(w@np.exp(off)),1e-10))
    else:b[0]=np.log(np.clip(w@y,1e-8,1-1e-8)/(1-np.clip(w@y,1e-8,1-1e-8)))
    r=minimize(f,b,jac=True,method='L-BFGS-B',options={'maxiter':2000,'ftol':1e-12,'gtol':1e-8})
    gradmax=float(np.max(np.abs(f(r.x)[1])))
    assert np.isfinite(r.fun) and gradmax<1e-4,(r.message,gradmax)
    beta=np.zeros(x.shape[1]);beta[use]=r.x[1:]/sd[use]
    pred=at@r.x+offt
    return pred,beta,gradmax
def loss(y,eta,kind):
    return np.logaddexp(0,eta)-y*eta if kind=='binomial' else np.exp(eta)-y*eta
def analyze(d,x,names,threshold,pen,kind,endpoint):
    s=d['SRE_activity_'+str(threshold)].to_numpy(float);l=d['LRE_activity_'+str(threshold)].to_numpy(float)
    assert ((s>=0)&(l>=0)&(s%1==0)&(l%1==0)).all()
    m=(s+l)>0 if kind=='binomial' else np.ones(len(d),bool)
    q=d.loc[m].reset_index(drop=True);a=x[m]
    y=s[m]/(s[m]+l[m]) if kind=='binomial' else (s[m] if endpoint=='SRE' else l[m])
    off=np.zeros(len(q)) if kind=='binomial' else np.log(q.recording_duration.to_numpy(float))
    regs=sorted(q.study_region.unique());assert len(regs)==3
    out={'threshold':threshold,'penalty':pen,'kind':kind,'endpoint':endpoint,'n_rows':len(q),'n_sites':int(q.hedgerow_ID.nunique()),'folds':[],'within_region':[]}
    for reg in regs:
        test=q.study_region.eq(reg).to_numpy();tr=~test
        z=q.loc[test];w=weights(q.loc[tr]);wt=weights(z,False)
        assert z.hedgerow_ID.nunique()>=30
        assert s[m][test].sum()>0 and l[m][test].sum()>0
        p0,_,g0=fit(a[tr,:-1],y[tr],w,a[test,:-1],pen,kind,off[tr],off[test])
        p1,beta,g1=fit(a[tr],y[tr],w,a[test],pen,kind,off[tr],off[test])
        a0=float(wt@loss(y[test],p0,kind));a1=float(wt@loss(y[test],p1,kind))
        out['folds'].append({'region':reg,'sites':int(z.hedgerow_ID.nunique()),'nights':int(test.sum()),'loss_base':a0,'loss_plus_connectivity':a1,'gain':a0-a1,'training_connectivity_slope':float(beta[-1]),'max_gradient':max(g0,g1)})
        _,b,g=fit(a[test],y[test],wt,a[test],pen,kind,off[test],off[test])
        out['within_region'].append({'region':reg,'connectivity_log_slope_per_end':float(b[-1]),'ratio_per_end':float(np.exp(b[-1])),'max_gradient':g})
    v=np.array([k['gain'] for k in out['folds']])
    out.update(mean_gain=float(v.mean()),positive_regions=int((v>0).sum()),min_leave_region_gain=float((v.sum()-v).min()/2),transfer_screen=bool(v.mean()>0 and (v>0).sum()>=2 and (v.sum()-v).min()/2>0))
    return out
def hedge():
    d=need_file('hedgerows.csv','694b87568735087a0e73ddcfae8e47d821be46eeb269414d15eed4bfab94d52e')
    assert len(d)==1227 and d.hedgerow_ID.nunique()==448 and not d.duplicated(['hedgerow_ID','date']).any()
    assert (d.recording_duration>0).all() and (d.night_length>0).all()
    assert (d.groupby('hedgerow_ID').study_region.nunique()==1).all()
    assert (d.groupby('hedgerow_ID').connectivity.nunique()==1).all()
    a,names=design(d)
    R['hedgerow']={'status':'FROZEN_ANALYSIS','regions':[{'region':str(k),'sites':int(v.hedgerow_ID.nunique()),'nights':len(v),'connectivity_levels':sorted(map(int,v.connectivity.unique()))} for k,v in d.groupby('study_region')],'predictors':names,'results':[]}
    for th,pen in [(90,.05),(50,.05),(90,.01),(90,.2)]:
        R['hedgerow']['results'].append(analyze(d,a,names,th,pen,'binomial','SRE_share'));save()
    for e in ['SRE','LRE']:
        R['hedgerow']['results'].append(analyze(d,a,names,90,.05,'poisson',e));save()
    R['hedgerow']['status']='ANALYSIS_COMPLETE'
for key,fun in [('solar',solar),('hedgerow',hedge)]:
    try:fun()
    except Exception as e:R[key].update(status='SOURCE_OR_QC_STOP',error_type=type(e).__name__,error=str(e)[:400])
    save()
R['status']='COMPLETE';save()
