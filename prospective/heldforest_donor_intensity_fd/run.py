"""Forest-held-out relative capture intensity and vertical functional transfer."""
import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.optimize import minimize
try:
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'heldforest_horizontal_wing_fd'))
    from run import fit_wing, norm, structure
finally:
    sys.path.pop(0)

def donor_scores(train, test):
    # All relative intensities are within panel, never absolute cross-study rates.
    t=train.copy()
    t['rate']=t.U/t.r+t.L
    t['center']=np.log(t.rate)-np.log(t.rate).groupby(t.panel).transform('mean')
    donors=t.groupby(['sp','forest']).center.mean().groupby('sp').agg(['mean','count'])
    d=test.join(donors,on='sp')
    n=d['count'].fillna(0).to_numpy()
    v=d['mean'].fillna(0).to_numpy()
    # Conditional multinomial model, only the recorded donor roster is a choice set.
    # Fixed Gaussian ridge penalty, equal forest and equal panel within forest.
    species=sorted(t.sp.unique()); idx={s:i for i,s in enumerate(species)}
    groups=[]
    n_panel=t.groupby('forest').panel.nunique()
    for (f,p),g in t.groupby(['forest','panel']):
        ii=np.array([idx[s] for s in g.sp])
        groups.append((ii,norm(g.rate),1/n_panel[f]))
    def loss(b):
        val=.125*(b@b); grad=.25*b
        for ii,y,w in groups:
            z=b[ii]; l=logsumexp(z)
            val+=w*(l-y@z)
            np.add.at(grad,ii,w*(np.exp(z-l)-y))
        return val,grad
    opt=minimize(loss,np.zeros(len(species)),jac=True,method='L-BFGS-B',options={'gtol':1e-9,'ftol':1e-14,'maxiter':1000})
    assert np.max(np.abs(loss(opt.x)[1]))<1e-5
    return n,np.exp(v),np.exp(v*n/(n+1)),np.exp([opt.x[idx[s]] if s in idx else 0 for s in test.sp])

def forecast(c,h,n,verify):
    t=c[c.U+c.L>=n].copy()
    if verify:t=t[t.flag.eq(0)]
    t['q']=(t.U+.5)/(t.U+.5+t.r*(t.L+.5))
    rows=[]
    for f in sorted(t.forest.unique()):
        train=t[t.forest!=f].copy(); test=t[t.forest==f].copy()
        assert f not in set(train.forest)
        donors=train.groupby(['sp','forest']).q.mean().groupby('sp').agg(['mean','count'])
        common=train.groupby('forest').q.mean().mean()
        test=test.join(donors,on='sp')
        test['n_history']=test['count'].fillna(0).astype(int)
        test['history']=test['mean'].fillna(common)
        test['wing_q']=fit_wing(train,test,common)
        test['blend']=np.where(test.wing.notna(),(test.n_history*test.history+test.wing_q)/(test.n_history+1),test.history)
        test['common']=common
        test.drop(columns=['mean','count'],inplace=True)
        test['n_intensity'],test['donor'],test['donor_shrink'],test['donor_choice']=donor_scores(train,test)
        # Confirm changing held-out response has no effect on intensity estimate.
        modified=test.assign(U=1000,L=1)
        alt=donor_scores(train,modified)
        for a,b in zip(alt,[test.n_intensity,test.donor,test.donor_shrink,test.donor_choice]):
            np.testing.assert_allclose(a,b,rtol=0,atol=1e-12)
        test['observed_q']=test.U/(test.U+test.r*test.L)
        test['rate']=test.U/test.r+test.L
        test['training_forests']=train.forest.nunique()
        rows.append(test)
    return pd.concat(rows,ignore_index=True).merge(h,on=['forest','sp'],how='left',validate='m:1')

def evaluate(pred,k,domain,history2=False):
    if domain=='H_matched':pred=pred[pred.H.notna()]
    if history2:pred=pred[pred.n_intensity>=2]
    result=[]
    for (f,p),g in pred.groupby(['forest','panel']):
        assert g.sp.is_unique and g.r.nunique()==1
        for axis in ['composition','wing','PF','AR']:
            d=g if axis=='composition' else g.dropna(subset=[axis])
            if len(d)<k or min(d.U.sum(),d.L.sum())<=0:continue
            wobs=norm(d.rate); qobs=d.observed_q.to_numpy()
            uobs=norm(d.U); lobs=norm(d.L)
            z=None if axis=='composition' else d[axis].to_numpy()
            if z is not None and np.ptp(z)<=1e-12:continue
            actual=structure(wobs,qobs,z) if z is not None else {}
            arms=[('uniform',np.ones(len(d))),('donor',d.donor),('donor_shrink',d.donor_shrink),('donor_choice',d.donor_choice),('oracle_weight',wobs)]
            if domain=='H_matched':arms.append(('H',d.H))
            for weight,w in arms:
                w=norm(w)
                for model in ['blend','common','history','wing_q','oracle_q']:
                    q=qobs if model=='oracle_q' else d[model].to_numpy()
                    up=norm(w*q);lo=norm(w*(1-q))
                    rec=dict(forest=f,panel=p,axis=axis,weight=weight,model=model,n=len(d),captures=int((d.U+d.L).sum()),history=int((d.n_history>0).sum()),donors2=int((d.n_intensity>=2).sum()),TV=(abs(up-uobs).sum()+abs(lo-lobs).sum())/4,pooled_TV=abs(w-wobs).sum()/2,upper_error=abs(w@q-wobs@qobs))
                    if z is not None:
                        s=structure(w,q,z)
                        for key in s: rec[key+'_error']=abs(s[key]-actual[key]);rec[key+'_obs']=actual[key];rec[key+'_pred']=s[key]
                    result.append(rec)
    return pd.DataFrame(result)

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
    panels=[];preds=[]
    for tag,n,verify,k,h2 in [('main',5,False,3,False),('ten',10,False,3,False),('verified_zero',5,True,3,False),('five_species',5,False,5,False),('two_donors',5,False,3,True)]:
        p=forecast(c,h,n,verify);p['scenario']=tag;preds.append(p)
        for domain in ['archive','H_matched']:
            e=evaluate(p,k,domain,h2);e['scenario']=tag;e['domain']=domain;panels.append(e)
    p=pd.concat(preds);e=pd.concat(panels,ignore_index=True)
    p.to_csv(out/'predictions.csv',index=False);e.to_csv(out/'panel_metrics.csv',index=False)
    metrics=['TV','pooled_TV','upper_error']+[k for k in e if k.endswith('_error') and k!='upper_error']
    keys=['scenario','domain','axis','weight','model']
    forest=e.groupby(keys+['forest'])[metrics].mean().reset_index()
    forest.to_csv(out/'forest_metrics.csv',index=False)
    summ=forest.groupby(keys)[metrics].mean().reset_index()
    summ['forests']=forest.groupby(keys).forest.nunique().values
    summ.to_csv(out/'summary.csv',index=False)
    comp=[]
    for (tag,domain,axis),g in forest.groupby(['scenario','domain','axis']):
        for metric in (['TV','pooled_TV','upper_error'] if axis=='composition' else ['F_error','gap_error','raoU_error','raoL_error']):
            w=g.pivot(index='forest',columns=['weight','model'],values=metric)
            pairs=[(('uniform','blend'),(a,'blend')) for a in ['donor','donor_shrink','donor_choice']]
            pairs += [(('donor_choice','common'),('donor_choice','blend')),(('donor_choice','history'),('donor_choice','blend')),(('donor','history'),('donor','blend'))]
            if domain=='H_matched':pairs += [(('H','blend'),(a,'blend')) for a in ['donor','donor_shrink','donor_choice']]
            for base,alt in pairs:
                if base not in w or alt not in w:continue
                z=(w[base]-w[alt]).dropna()
                if not len(z):continue
                rng=np.random.default_rng(20261220);bs=rng.choice(z.to_numpy(),(10000,len(z)),replace=True).mean(1)
                comp.append(dict(scenario=tag,domain=domain,axis=axis,metric=metric,base=':'.join(base),alt=':'.join(alt),forests=len(z),base_loss=w.loc[z.index,base].mean(),alt_loss=w.loc[z.index,alt].mean(),gain=z.mean(),wins=int((z>1e-12).sum()),delete_min=min((z.sum()-z)/(len(z)-1)) if len(z)>1 else np.nan,bootstrap_lo=np.quantile(bs,.025),bootstrap_hi=np.quantile(bs,.975)))
    comp=pd.DataFrame(comp);comp.to_csv(out/'comparisons.csv',index=False)
    o=e[(e.weight=='oracle_weight')&(e.model=='oracle_q')]
    assert o[metrics].max().max()<1e-10
    support=e.query("scenario=='main' and weight=='uniform' and model=='blend'").groupby(['domain','axis']).agg(forests=('forest','nunique'),panels=('panel','size'),rows=('n','sum'),captures=('captures','sum'),history=('history','sum'),donors2=('donors2','sum'))
    print('SUPPORT\n'+support.to_string())
    print('MAIN\n'+summ.query("scenario=='main' and model=='blend'")[['domain','axis','weight','forests','TV','pooled_TV','F_error','gap_error','raoU_error','raoL_error']].round(5).to_string(index=False))
    print('COMPARISONS\n'+comp.query("scenario=='main' and metric in ['TV','pooled_TV','F_error','gap_error']").round(5).to_string(index=False))
    print('SENSITIVITY\n'+comp.query("scenario!='main' and base=='uniform:blend' and metric in ['TV','pooled_TV','F_error','gap_error'] and axis in ['composition','wing']").round(5).to_string(index=False))
    print('PASS exact oracle, held forest exclusion, response perturbation, fixed source')
if __name__=='__main__':main()
