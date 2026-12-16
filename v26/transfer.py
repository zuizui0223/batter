"""Matched rank predictions, excluding the test forest and both focal genera."""
import numpy as np
import pandas as pd
from scipy.special import expit
from morph import data, I, J, G, X, Y, diff, out, weights, counts

def fit(x, w, penalty):
    # Each row is the trait vector of the higher species minus that of the lower.
    beta=np.zeros(x.shape[1])
    def loss(b):
        return w@np.logaddexp(0,-(x@b)) + penalty*(b@b)/2
    for _ in range(70):
        p=expit(-x@beta)
        grad=penalty*beta-x.T@(w*p)
        if abs(grad).max()<1e-9:
            return beta
        h=(x.T*(w*p*(1-p)))@x+penalty*np.eye(len(beta))
        step=np.linalg.solve(h,grad)
        for k in range(40):
            if loss(beta-step)<=loss(beta)+1e-12:
                break
            step/=2
        beta-=step
    raise RuntimeError('Logistic fit did not converge')

def run(case,baseline,ok,penalty):
    fields=baseline+['R']
    eligible=ok & np.isfinite(diff[:,X.columns.get_indexer(fields)]).all(1)
    ids=np.flatnonzero(eligible)
    # All models in a scenario share every training and test comparison.
    d=data.iloc[ids].copy()
    i,j=I[ids],J[ids]
    d['ga'],d['gb']=G[i],G[j]
    f,w=weights(d)
    y=Y[ids]
    A=X[fields].values
    dx=A[i]-A[j]
    cols=['base','plus_R','only_R']
    z=np.full((len(d),len(cols)),np.nan)
    residual=np.full(len(d),np.nan)
    ntrain=[]
    site=d.forest.values
    # One total unit per training forest split equally over eligible panels.
    panels,unique_panels=pd.factorize(d.panel)
    panel_site=pd.factorize(d.drop_duplicates('panel').set_index('panel').loc[unique_panels,'forest'])[0]
    for (s,g,h),test in d.groupby(['forest','ga','gb']).indices.items():
        train=(site!=s) & ~np.isin(G[i],[g,h]) & ~np.isin(G[j],[g,h])
        assert not train[test].any()
        pool=np.union1d(i[train],j[train])
        assert not np.isin(G[pool],[g,h]).any()
        a=A[pool]
        sd=a.std(axis=0,ddof=1)
        assert len(pool)>=3 and min(sd)>0
        nforest=len(set(site[train]))
        ntrain.append((nforest,len(pool)))
        nrows=np.bincount(panels[train],minlength=len(unique_panels))
        active=np.bincount(panel_site[nrows>0],minlength=1+max(panel_site))
        ta=panels[train]
        ww=1./(nrows[ta]*active[panel_site[ta]])
        assert np.isclose(ww.sum(),nforest)
        x=dx/sd
        for k,sl in enumerate([slice(None,-1),slice(None),slice(-1,None)]):
            b=fit(x[train,sl]*y[train,None],ww,penalty)
            z[test,k]=x[test,sl]@b
        # Conditional rank rule. Fit allometry on unique training taxa only.
        coef=np.linalg.lstsq(np.column_stack([np.ones(len(a)),a[:,:-1]]),a[:,-1],rcond=None)[0]
        residual[test]=dx[test,-1]-dx[test,:-1]@coef[1:]
    assert np.isfinite(z).all() and np.isfinite(residual).all()
    ll=-np.logaddexp(0,-z*y[:,None])
    hit=.5+.5*np.sign(np.column_stack([z,dx[:,-1],residual]))*y[:,None]
    gain=ll[:,1]-ll[:,0]
    d['gain']=gain
    d['base']=ll[:,0]
    d['plus_R']=ll[:,1]
    d['hit_base'],d['hit_plus_R']=hit[:,:2].T
    site_tab=d.groupby(['forest','panel'])[['gain','base','plus_R','hit_base','hit_plus_R']].mean().groupby(level=0).mean()
    site_tab['records']=d.groupby('forest').size()
    site_tab['case']=case
    site_tab['penalty']=penalty
    assert np.isclose(f@gain,site_tab.gain.mean())
    dele=[]
    for unit,vv in [('forest',np.unique(site)),('genus',np.unique(G[np.union1d(i,j)]))]:
        for v in vv:
            keep=(site!=v) if unit=='forest' else ((G[i]!=v)&(G[j]!=v))
            u,r=weights(d.iloc[keep])
            dele.append([case,penalty,unit,v,len(u),u@gain[keep],r@gain[keep]])
    summary=[]
    for weight,vec in [('forest',f),('dyad',w)]:
        summary.append([case,penalty,weight,*counts(d),*np.min(ntrain,axis=0),*list(vec@ll),vec@gain,
                        *list(vec@hit),sum(site_tab.gain>0)])
    record=d[['forest','panel','a','b']].copy()
    record['case']=case
    record['penalty']=penalty
    record['y']=y
    record[cols]=z
    record['residual']=residual
    return summary,dele,site_tab,record

if __name__=='__main__':
    masks=np.ones(len(data),bool)
    specs=[('FL',['FL'],masks),('FL_AR',['FL','AR'],masks),
           ('FL_AR_PF',['FL','AR','PF'],masks),('FL_AR_n10',['FL','AR'],data.min_n.values>=10),
           ('FL_AR_vouchers2',['FL','AR'],data.vouchers.values>=2),
           ('FL_AR_mass',['FL','AR','mass'],masks)]
    results,leave,sites,details=[],[],[],[]
    for case,base,ok in specs:
        for lam in ([1.,.1,10.] if case=='FL_AR' else [1.]):
            a,b,c,d=run(case,base,ok,lam)
            results+=a
            leave+=b
            sites.append(c)
            details.append(d)
    cols='case penalty weight taxa forests dyads records min_train_forests min_train_taxa base_log plus_R_log R_log gain hit_base hit_plus_R hit_R_trained hit_R_fixed hit_R_residual forests_improved'
    tbl=pd.DataFrame(results,columns=cols.split())
    print(tbl.round(4).to_string(index=False))
    tbl.to_csv(out/'transfer.csv',index=False)
    pd.concat(sites).to_csv(out/'sites.csv')
    pd.DataFrame(leave,columns='case penalty unit omitted records gain_forest gain_dyad'.split()).to_csv(out/'deletions.csv',index=False)
    pd.concat(details).to_csv(out/'predictions.csv',index=False)
