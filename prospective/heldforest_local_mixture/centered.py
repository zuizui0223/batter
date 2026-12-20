"""Conditional local recorded composition calibration, frozen design 2026-12-20."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.optimize import minimize

MODELS=['uniform','raw_H','H_cal','history','history_cal','H_history','species_re','species_only_re','centered_H','centered_H_history','centered_species_re','oracle_weight']
FEATURES={'H_cal':['lh'],'history_cal':['lp'],'H_history':['lh','lp'],'species_re':['lh','sp'],'species_only_re':['sp'],'centered_H':['lc'],'centered_H_history':['lc','lp'],'centered_species_re':['lc','sp']}
QNAMES=['blend','history','oracle_q']

def norm(x):
    x=np.asarray(x,float)
    assert np.isfinite(x).all() and np.all(x>=0) and x.sum()>0
    return x/x.sum()

def donors(c, exclude):
    # conditional relative recorded shares within each eligible complete panel
    t=c[~c.forest.isin(exclude)].copy()
    t['rate']=t.U/t.r+t.L
    t['share']=t.rate/t.groupby(['forest','panel']).rate.transform('sum')
    h=t.groupby(['forest','sp']).share.mean().groupby('sp').mean()
    assert len(h)>0 and (h>0).all()
    return h,float(h.median())

def features(t,c,target,h_table):
    chunks=[]
    for f,g in t.groupby('forest'):
        h,default=donors(c,{target,f})
        g=g.copy()
        g['lh']=np.log(g.H)
        ref=h_table[~h_table.forest.isin({target,f})].groupby('sp').lh.agg(['mean','count'])
        mu=g.sp.map(ref['mean'])
        supported=g.sp.map(ref['count']).fillna(0)>=2
        g['lc']=np.where(supported,g.lh-mu,0.)
        g['centered_supported']=supported
        g['lp']=np.log(g.sp.map(h).fillna(default))
        chunks.append(g)
    return pd.concat(chunks,ignore_index=True)

def design(t,model,sp):
    cols=[]
    for f in FEATURES[model]:
        if f=='sp':
            cols.extend([(t.sp==s).astype(float).to_numpy() for s in sp])
        else:cols.append(t[f].to_numpy())
    return np.column_stack(cols)

def fit(train,model,lam):
    sp=sorted(train.sp.unique()) if 'sp' in FEATURES[model] else []
    X=design(train,model,sp)
    groups=[]
    for (f,p),g in train.groupby(['forest','panel']):
        i=g.index.to_numpy()
        groups.append((X[i],norm(g.rate),1/train[train.forest==f].panel.nunique()))
    npos=sum(f!='sp' for f in FEATURES[model])
    def fg(b):
        loss=.5*lam*(b@b);grad=lam*b
        for x,y,w in groups:
            z=x@b;zz=z-logsumexp(z);p=np.exp(zz)
            loss-=w*(y@zz);grad+=w*(x.T@(p-y))
        return loss,grad
    opt=minimize(fg,np.zeros(X.shape[1]),jac=True,bounds=[(0,None)]*npos+[(None,None)]*(X.shape[1]-npos),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-8,'maxiter':1000})
    grad=fg(opt.x)[1]
    grad[:npos]=np.where(opt.x[:npos]<=1e-8,np.minimum(grad[:npos],0),grad[:npos])
    assert np.max(np.abs(grad))<1e-5,(model,opt.message,grad)
    return opt.x,sp

def weights(g,model,fitdata):
    if model=='uniform':return norm(np.ones(len(g)))
    if model=='raw_H':return norm(g.H)
    if model=='history':return norm(np.exp(g.lp))
    if model=='oracle_weight':return norm(g.rate)
    b,sp=fitdata[model];z=design(g,model,sp)@b
    return np.exp(z-logsumexp(z))

def structure(w,q,z):
    u=norm(w*q);l=norm(w*(1-q));m=w@q
    a=u@z;b=l@z;v=w@((z-w@z)**2)
    return np.array([m*(1-m)*(a-b)**2/v,a-b,2*u@((z-a)**2),2*l@((z-b)**2)])

def score(g,w,q,axis):
    y=norm(g.rate);qo=g.observed_q.to_numpy();u=norm(w*q);l=norm(w*(1-q))
    uo=norm(g.U);lo=norm(g.L)
    rec=dict(TV=.5*np.abs(w-y).sum(),KL=np.sum(y*np.log(y/w)),layerTV=.25*(np.abs(u-uo).sum()+np.abs(l-lo).sum()),upper_error=abs(w@q-y@qo))
    if axis!='composition':
        z=g[axis].to_numpy()
        obs=structure(y,qo,z);pred=structure(w,q,z)
        for name,e in zip(['F_error','gap_error','raoU_error','raoL_error'],np.abs(pred-obs)):rec[name]=e
    return rec

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--H',required=True);ap.add_argument('--capture',required=True);ap.add_argument('--decisions',required=True);ap.add_argument('--pred',required=True);ap.add_argument('--out',required=True)
    a=ap.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    cap=pd.read_csv(a.capture).query('use==True').copy()
    d=pd.read_csv(a.decisions).query("method=='capture' and binomial_archive_key==1 and count_total>=5")
    cap=cap.merge(d[['panel_id','taxon_key','archive_zero_unverified']],left_on=['panel','sp'],right_on=['panel_id','taxon_key'],validate='1:1')
    pred=pd.read_csv(a.pred)
    h_table=pd.read_csv(a.H).rename(columns={'species':'sp'});h_table['lh']=np.log(h_table.H)
    assert not h_table.duplicated(['sp','forest']).any()
    rows=[];coefs=[];coverage=[];preds=[]
    for scenario in ['main','ten','verified_zero','five_species']:
        c=cap.loc[(cap.U+cap.L>= (10 if scenario=='ten' else 5)) & ((cap.archive_zero_unverified==0) if scenario=='verified_zero' else True)].copy()
        t=pred[pred.scenario==scenario].copy()
        k=5 if scenario=='five_species' else 3
        t=t.groupby(['forest','panel']).filter(lambda g: len(g)>=k and min(g.U.sum(),g.L.sum())>0)
        for lam in ([.25,.05,1.] if scenario=='main' else [.25]):
            for f in sorted(t.forest.unique()):
                tr=features(t[t.forest!=f],c,f,h_table);te=features(t[t.forest==f],c,f,h_table)
                assert f not in set(tr.forest)
                assert len(tr)>0
                fitdata={m:fit(tr,m,lam) for m in FEATURES}
                for m,(b,sp) in fitdata.items():
                    coefs.extend(dict(scenario=scenario,penalty=lam,forest=f,model=m,parameter=name,value=v) for name,v in zip([x for x in FEATURES[m] if x!='sp']+sp,b))
                for panel,g in te.groupby('panel'):
                    if lam==.25:coverage.append(dict(scenario=scenario,forest=f,panel=panel,rows=len(g),training_forests=tr.forest.nunique(),captures=(g.U+g.L).sum(),known_species=g.sp.isin(tr.sp).sum(),centered_supported=g.centered_supported.sum()))
                    for m in MODELS:
                        w=weights(g,m,fitdata)
                        if lam==.25:
                            preds.extend(dict(scenario=scenario,forest=f,panel=panel,sp=s,model=m,weight=v,observed=o) for s,v,o in zip(g.sp,w,norm(g.rate)))
                        for axis in ['composition','wing','AR','PF']:
                            e=g if axis=='composition' else g.dropna(subset=[axis])
                            if len(e)<k or min(e.U.sum(),e.L.sum())<=0 or (axis!='composition' and np.ptp(e[axis])<=1e-12):continue
                            we=weights(e,m,fitdata)
                            for qn in QNAMES:
                                q=e['observed_q' if qn=='oracle_q' else qn].to_numpy()
                                rec=score(e,we,q,axis)
                                rows.append(dict(scenario=scenario,penalty=lam,forest=f,panel=panel,axis=axis,model=m,q=qn,n=len(e),**rec))
    a=pd.DataFrame(rows);metrics=['TV','KL','layerTV','upper_error','F_error','gap_error','raoU_error','raoL_error']
    o=a[(a.model=='oracle_weight')&(a.q=='oracle_q')]
    assert o[metrics].max().max()<1e-10
    a.to_csv(out/'panel_metrics.csv',index=False)
    pd.DataFrame(coefs).to_csv(out/'coefficients.csv',index=False)
    pd.DataFrame(coverage).to_csv(out/'coverage.csv',index=False)
    pd.DataFrame(preds).to_csv(out/'weights.csv',index=False)
    keys=['scenario','penalty','axis','model','q']
    forest=a.groupby(keys+['forest'])[metrics].mean().reset_index()
    forest.to_csv(out/'forest_metrics.csv',index=False)
    summary=forest.groupby(keys)[metrics].mean().reset_index()
    summary['forests']=forest.groupby(keys).forest.nunique().values
    summary.to_csv(out/'summary.csv',index=False)
    results=[]
    for (s,lam,axis,qn),g in forest.groupby(['scenario','penalty','axis','q']):
        for metric in (['TV','KL','layerTV','upper_error'] if axis=='composition' else ['F_error','gap_error','raoU_error','raoL_error']):
            w=g.pivot(index='forest',columns='model',values=metric)
            for alt in ['H_cal','history','history_cal','H_history','species_re','species_only_re','centered_H','centered_H_history','centered_species_re']:
                for base in ['uniform','raw_H','history_cal','species_only_re']:
                    if alt==base:continue
                    z=(w[base]-w[alt]).dropna()
                    if not len(z):continue
                    bs=np.random.default_rng(20261220).choice(z.to_numpy(),(10000,len(z)),replace=True).mean(1)
                    results.append(dict(scenario=s,penalty=lam,axis=axis,q=qn,metric=metric,base=base,alt=alt,forests=len(z),base_loss=w.loc[z.index,base].mean(),alt_loss=w.loc[z.index,alt].mean(),gain=z.mean(),wins=(z>1e-12).sum(),delete_min=min((z.sum()-z)/(len(z)-1)) if len(z)>1 else np.nan,lo=np.quantile(bs,.025),hi=np.quantile(bs,.975)))
    pd.DataFrame(results).to_csv(out/'comparisons.csv',index=False)
    print(summary.query("scenario=='main' and penalty==.25 and q=='blend'")[['axis','model','forests','TV','KL','layerTV','F_error','gap_error']].round(6).to_string(index=False))
    print('PASS oracle, holdout and optimization checks')
if __name__=='__main__':main()
