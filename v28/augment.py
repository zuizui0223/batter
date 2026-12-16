"""Compare rank models on matched support, including all errors and all successes."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v26'))
from phylo import a
from morph import T,lsa,data,I,J,G,Y,weights,counts
from transfer import fit

diet=list(a.filter(regex='^det_'))
food=a[a.diet_complete==1][['taxon_key']+diet].drop_duplicates().set_index('taxon_key')/100
assert len(diet)==10 and food.index.is_unique and np.allclose(food.sum(axis=1),1)
traits=T[['R','PF','AR','FL']].copy()
traits['S']=np.sqrt(T.LD3*T.LD5)/T.FL
traits['Band']=lsa.Band
traits=np.log(traits).join(food)
assert traits.index.equals(T.index)
families={'PF':['PF'],'Band':['Band'],'diet':diet,'S':['S'],'AR':['AR'],'FL':['FL']}
common=['PF','Band']+diet
families['call_diet']=common
F=data.forest.to_numpy()
P=pd.factorize(data.panel)[0]
site=pd.factorize(F)[0]
ps=site[np.unique(P,return_index=True)[1]]
assert np.array_equal(ps[P],site)
near=data.abs_loggap.to_numpy()<=np.log(1.05)+1e-12
options={'all':np.ones(len(data),bool),'n10':data.min_n.values>=10,
         'vouchers2':data.vouchers.values>=2,'train_close':near}
def refit(mask,extras,lam,test_mask=None):
    """Pairwise logistic model. Recompute scaling and training weights in each fold."""
    sel=np.flatnonzero(mask if test_mask is None else test_mask)
    fields=['R']+extras
    A=traits[fields].values
    dx=A[I]-A[J]
    assert np.isfinite(dx[sel]).all()
    j=data.iloc[sel].copy()
    j['ga'],j['gb']=G[I[sel]],G[J[sel]]
    logit=np.full((len(sel),2),np.nan)
    support=np.empty((len(sel),3),int)
    for (s,ga,gb),dest in j.groupby(['forest','ga','gb']).indices.items():
        t=mask & (F!=s) & ~np.isin(G[I],[ga,gb]) & ~np.isin(G[J],[ga,gb])
        pool=np.union1d(I[t],J[t])
        assert not set(G[pool])&{ga,gb} and s not in set(F[t])
        n=[len(set(F[t])),len(pool),len(set(G[pool]))]
        support[dest]=n
        if not np.all(np.array(n)>=[5,8,5]):
            continue
        v=A[pool].copy()
        scale=v.std(axis=0,ddof=1)
        # Drop invariant dimensions, even if they vary in the target genera.
        varying=np.ptp(v,axis=0)>1e-12
        assert varying[0]
        d=dx[:,varying]/scale[varying]
        nt=np.bincount(P[t],minlength=len(ps))
        npan=np.bincount(ps[nt>0],minlength=max(site)+1)
        w=1./(nt[P[t]]*npan[site[t]])
        assert np.isclose(w.sum(),n[0])
        h=d[t]*Y[t,None]
        for m,end in enumerate([1,d.shape[1]]):
            b=fit(h[:,:end],w,lam)
            logit[dest,m]=d[sel[dest],:end]@b
    j['obs']=Y[sel]
    j[['train_forests','train_taxa','train_genera']]=support
    j[['base','extra']]=logit
    return j

def report(j,which):
    g=j.loc[which].dropna(subset=['extra']).copy()
    if not len(g):return None
    s=g[['base','extra']].values*g.obs.to_numpy()[:,None]
    ll=-np.logaddexp(0,-s)
    hit=np.sign(s)*.5+.5
    u,w=weights(g)
    g['gain']=ll[:,1]-ll[:,0]
    g['base_hit'],g['extra_hit']=hit.T
    g['change']=hit[:,1]-hit[:,0]
    h=g.groupby(['forest','panel'])[['gain','change']].mean().groupby(level=0).mean()
    assert np.allclose([h.gain.mean(),h.change.mean()],u@g[['gain','change']].values)
    loo=(h.gain.sum()-h.gain)/(len(h)-1) if len(h)>1 else pd.Series([np.nan])
    return [int(which.sum()),*counts(g),*list(u@ll),u@g.gain,w@g.gain,*list(u@hit),*list(w@hit),
            sum(h.gain>1e-12),loo.min(),loo.max(),sum(hit[:,0]==0),sum(g.change==1),
            sum(g.change==-1),sum(g.change.abs()==.5),sum(hit[:,0]==.5)]
def main():
    results=[]
    logs=[]
    for label,features in families.items():
        for cohort in (['available','common'] if label!='call_diet' else ['common']):
            req=common+['AR','FL','S'] if cohort=='common' else features
            has=traits[list(dict.fromkeys(req))].notna().all(axis=1).values
            available=has[I]&has[J]
            for case,ok in options.items():
                if cohort=='common' and case!='all':continue
                for lam in ([1.,.1,10.] if cohort=='available' and case=='all' else [1.]):
                    j=refit(available&ok,features,lam)
                    cut=j.abs_loggap<=np.log(1.05)+1e-12
                    tests={'near':cut}
                    if case=='all' and lam==1.:
                        tests.update(far=~cut,near025=j.abs_loggap<=np.log(1.025)+1e-12,
                                     near10=j.abs_loggap<=np.log(1.1)+1e-12,
                                     near_between=cut&~j.congeneric)
                        logs.append(j.assign(model=label,cohort=cohort))
                    for name,test in tests.items():
                        r=report(j,test)
                        if r is not None:results.append([label,cohort,case,lam,name,*r])
    cols=('model cohort case lambda subset eligible taxa forests dyads records base_ll extra_ll gain_forest gain_dyad '
          'base_forest extra_forest base_dyad extra_dyad improved loo_min loo_max errors corrected newly_wrong '
          'half_changes base_ties')
    tab=pd.DataFrame(results,columns=cols.split())
    tab.to_csv(out/'augmentation.csv',index=False)
    z=pd.concat(logs)
    z.to_csv(out/'predictions.csv',index=False)
    top=tab[(tab['lambda']==1)&(tab['case']=='all')&(tab.subset=='near')]
    print(top.round(4).to_string(index=False))
    # All comparisons of the common cohort should use identical splits and baselines.
    u=z[z.cohort=='common'].groupby(['forest','panel','a','b'])
    assert (u.size()==len(families)).all() and (u.base.nunique(dropna=False)==1).all()
    top.to_csv(out/'primary.csv',index=False)
if __name__=='__main__':
    main()
