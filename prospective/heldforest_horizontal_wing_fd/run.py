"""Fixed horizontal surface + out-of-forest vertical predictions, conditional on recorded roster."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import minimize

def fit_wing(train, x, common):
    t=train.dropna(subset=['wing']).copy()
    if t.wing.nunique()<3: return np.full(len(x),common)
    # Equal total training weight by forest; soft response is effort-standardized allocation.
    w=1/t.groupby('forest').sp.transform('size').to_numpy()
    mu=np.average(t.wing,weights=w)
    sd=np.sqrt(np.average((t.wing-mu)**2,weights=w))
    X=np.c_[np.ones(len(t)),(t.wing-mu)/sd]
    y=t.q.to_numpy()
    def obj(b):
        z=X@b
        return np.sum(w*(np.logaddexp(0,z)-y*z))+.5*b[1]**2
    def grad(b):
        return X.T@(w*(expit(X@b)-y))+np.array([0,b[1]])
    opt=minimize(obj,[0.,0.],jac=grad,method='BFGS',options={'gtol':1e-8})
    if np.max(np.abs(grad(opt.x)))>1e-6: raise RuntimeError(opt.message)
    return np.where(x.wing.notna(),expit(opt.x[0]+opt.x[1]*(x.wing-mu)/sd),common)

def norm(x):
    x=np.asarray(x,float); assert np.all(x>=0) and x.sum()>0
    return x/x.sum()

def structure(w,q,z):
    # Probability mass over species and two strata.
    w=norm(w); u=w*q; l=w*(1-q); m=u.sum()
    up=norm(u); lo=norm(l)
    z=np.asarray(z,float)
    a=up@z; b=lo@z; pooled=w@z
    v=w@((z-pooled)**2)
    between=m*(1-m)*(a-b)**2
    # Rao squared distances = twice within-stratum weighted variance.
    return dict(F=between/v if v>1e-14 else np.nan,gap=a-b,
                raoU=2*(up@((z-a)**2)),raoL=2*(lo@((z-b)**2)),meanU=a,meanL=b)

def forecast(c,h,trait,min_n,verified=False):
    t=c[c.U+c.L>=min_n].copy()
    if verified:t=t[t.flag.eq(0)]
    t['q']=(t.U+.5)/(t.U+.5+t.r*(t.L+.5))
    # No target forest records can contribute even indirectly to the species mean or wing fit.
    rows=[]
    for f in sorted(set(t.forest)&set(h.forest)):
        train=t[t.forest!=f].copy(); test=t[t.forest==f].merge(h,on=['forest','sp'],validate='m:1')
        if not len(test):continue
        assert f not in set(train.forest)
        donors=train.groupby(['sp','forest']).q.mean().groupby('sp').agg(['mean','count'])
        common=train.groupby('forest').q.mean().mean()
        test=test.join(donors,on='sp')
        test['n_history']=test['count'].fillna(0).astype(int)
        test['history']=test['mean'].fillna(common)
        test['wing_q']=fit_wing(train,test,common)
        test['blend']=np.where(test.wing.notna(),
            (test.n_history*test.history+test.wing_q)/(test.n_history+1),test.history)
        test['common']=common
        test['observed_q']=test.U/(test.U+test.r*test.L)
        test['rate']=test.U/test.r+test.L
        test['training_forests']=train.forest.nunique()
        rows.append(test)
    return pd.concat(rows,ignore_index=True)

def evaluate(pred,traits,min_species):
    out=[]
    for (f,p),g in pred.groupby(['forest','panel']):
        assert g.sp.is_unique and g.r.nunique()==1
        for axis in ['composition']+traits:
            d=g if axis=='composition' else g.dropna(subset=[axis])
            if len(d)<min_species or min(d.U.sum(),d.L.sum())<=0: continue
            wobs=norm(d.rate); qobs=d.observed_q.to_numpy()
            uobs=norm(d.U);lobs=norm(d.L)
            z=d[axis].to_numpy() if axis!='composition' else None
            if z is not None and np.ptp(z)<=1e-12:continue
            actual=structure(wobs,qobs,z) if z is not None else {}
            for weight,w in [('H',d.H),('uniform',np.ones(len(d))),('oracle_weight',wobs)]:
                for model in ['common','wing_q','history','blend','oracle_q']:
                    q=qobs if model=='oracle_q' else d[model].to_numpy()
                    w=norm(w); up=norm(w*q);lo=norm(w*(1-q))
                    rec=dict(forest=f,panel=p,axis=axis,weight=weight,model=model,n=len(d),
                             captures=int((d.U+d.L).sum()),n_history=int((d.n_history>0).sum()),
                             n_wing=int(d.wing.notna().sum()),TV=(np.abs(up-uobs).sum()+np.abs(lo-lobs).sum())/4,
                             upper_error=abs(w@q-wobs@qobs))
                    if z is not None:
                        s=structure(w,q,z)
                        for k in s:
                            rec[k+'_obs']=actual[k];rec[k+'_pred']=s[k];rec[k+'_error']=abs(s[k]-actual[k])
                    out.append(rec)
    return pd.DataFrame(out)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--capture',required=True);ap.add_argument('--decisions',required=True);ap.add_argument('--coverage',required=True);ap.add_argument('--H',required=True);ap.add_argument('--out',required=True);a=ap.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    c=pd.read_csv(a.capture).query('use==True').copy()
    assert c.forest.nunique()==15 and len(c)==238
    d=pd.read_csv(a.decisions)
    flags=d.query("method=='capture' and binomial_archive_key==1 and count_total>=5")[['panel_id','taxon_key','archive_zero_unverified']]
    c=c.merge(flags,left_on=['panel','sp'],right_on=['panel_id','taxon_key'],validate='1:1').rename(columns={'archive_zero_unverified':'flag'})
    cov=pd.read_csv(a.coverage)[['taxon_key','v42']].rename(columns={'taxon_key':'sp','v42':'wing'})
    assert cov.sp.is_unique
    # Source spelling kept exactly as in frozen H. No unverified alias expansion.
    c=c.merge(cov,on='sp',how='left',validate='m:1')
    c['wing']=np.log(c.wing.where(c.wing>0))
    for col in ['PF','AR']:
        t=d[['taxon_key',col]].dropna().drop_duplicates()
        assert t.taxon_key.is_unique
        c=c.merge(t.rename(columns={'taxon_key':'sp'}),on='sp',how='left',validate='m:1')
        c[col]=np.log(c[col].where(c[col]>0))
    # Scale traits by fixed species roster (no response information involved).
    for col in ['wing','PF','AR']:
        t=c[['sp',col]].dropna().drop_duplicates()[col]
        c[col]=(c[col]-t.mean())/t.std(ddof=0)
    h=pd.read_csv(a.H).rename(columns={'species':'sp'})
    assert not h.duplicated(['forest','sp']).any() and (h.H>0).all()
    panels=[]; preds=[]
    for tag,n,verify,k in [('main',5,False,3),('ten',10,False,3),('verified_zero',5,True,3),('five_species',5,False,5)]:
        p=forecast(c,h,None,n,verify)
        p['scenario']=tag;preds.append(p)
        e=evaluate(p,['wing','PF','AR'],k);e['scenario']=tag;panels.append(e)
    p=pd.concat(preds); e=pd.concat(panels,ignore_index=True)
    p.to_csv(out/'predictions.csv',index=False);e.to_csv(out/'panel_metrics.csv',index=False)
    metrics=[k for k in e if k in ['TV','upper_error'] or k.endswith('_error')]
    keys=['scenario','axis','weight','model']
    forest=e.groupby(keys+['forest'])[metrics].mean().reset_index()
    forest.to_csv(out/'forest_metrics.csv',index=False)
    summ=forest.groupby(keys)[metrics].agg('mean').reset_index()
    summ['forests']=forest.groupby(keys).forest.nunique().values
    summ.to_csv(out/'summary.csv',index=False)
    comparisons=[]
    for (tag,axis),g in forest.groupby(['scenario','axis']):
        for metric in (['TV','upper_error'] if axis=='composition' else ['F_error','gap_error','raoU_error','raoL_error']):
            w=g.pivot(index='forest',columns=['weight','model'],values=metric)
            for base,alt in [(('H','common'),('H','blend')),(('H','history'),('H','blend')),(('H','wing_q'),('H','blend')),(('uniform','blend'),('H','blend'))]:
                z=(w[base]-w[alt]).dropna()
                if len(z)==0:continue
                rng=np.random.default_rng(20261220);bs=rng.choice(z.to_numpy(),(10000,len(z)),replace=True).mean(1)
                comparisons.append(dict(scenario=tag,axis=axis,metric=metric,base=':'.join(base),alt=':'.join(alt),forests=len(z),base_loss=w.loc[z.index,base].mean(),alt_loss=w.loc[z.index,alt].mean(),gain=z.mean(),wins=int((z>1e-12).sum()),delete_min=min((z.sum()-z)/(len(z)-1)) if len(z)>1 else np.nan,bootstrap_lo=np.quantile(bs,.025),bootstrap_hi=np.quantile(bs,.975)))
    comp=pd.DataFrame(comparisons);comp.to_csv(out/'comparisons.csv',index=False)
    print(p[p.scenario.eq('main')].groupby('forest').agg(rows=('sp','size'),species=('sp','nunique'),history=('n_history',lambda x:(x>0).sum()),wing=('wing','count')).to_string())
    print(comp.query("scenario=='main' and metric in ['TV','F_error','gap_error']").round(5).to_string(index=False))
    # Exact oracle identity on every evaluable panel.
    o=e[(e.weight=='oracle_weight')&(e.model=='oracle_q')]
    assert o[metrics].max().max()<1e-10
    print('PASS oracle identity, forest holdouts and source roster checks')

if __name__=='__main__':main()
