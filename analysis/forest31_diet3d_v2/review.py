from pathlib import Path
import pandas as pd,numpy as np
from scipy.special import ndtr
from scipy.stats import wilcoxon
from itertools import permutations,product
P=Path(__file__).resolve().parent.parent/'forest31_3dsdm_v1'
O=P/'outputs';I=P/'inputs'
E=pd.read_csv(O/'held_genus_affinity_estimates.csv')
M=pd.read_csv(O/'oracle_external_diet_membership.csv.gz')
R=pd.read_csv(I/'fruit_resource_candidates.csv.gz')
def calc(q,p):
    # exclude singleton forests, then same group-equal slope as PR191
    f=q.forest.to_numpy()
    idx=[np.flatnonzero(f==x) for x in np.unique(f) if (f==x).sum()>1]
    p=np.asarray(p)
    # p: (rows, permutations)
    if p.ndim==1:p=p[:,None]
    y=q.upper_share.to_numpy()
    num=np.zeros(p.shape[1]);den=num.copy()
    for i in idx:
        pp=p[i]-p[i].mean(axis=0);yy=y[i]-y[i].mean()
        num+=np.mean(pp*yy[:,None],axis=0);den+=np.mean(pp**2,axis=0)
    return np.divide(num,den,out=np.full_like(num,np.nan),where=den>1e-12),num
rng=np.random.default_rng(37291)
rows=[]
for mode,cohort in [('dual','joint'),('stature','mass_only')]:
    q=M[(M['mode']==mode)&(M.cohort==cohort)&(M.panel=='presence_union_15km')].copy().reset_index(drop=True)
    ee=E[(E['mode']==mode)&(E.cohort==cohort)&(E.model=='generic')].set_index('bat_key')
    bats=np.array(sorted(q.bat_key.unique()));nn=len(bats);genera=ee.loc[bats,'genus'].to_numpy();means=ee.loc[bats,'stature_obs'].to_numpy();width=ee.loc[bats,'width_obs'].to_numpy()
    # For each recipient row use recipient-specific fold scale; assign donor external diet centroid globally, preserve missing observations.
    matrix=[]
    for r in q.itertuples():
        z=R[(R.forest==r.forest)&(R.resource_panel==r.panel)].dropna(subset=['log_stature']+(['log_width'] if mode=='dual' else []))
        sc=ee.loc[r.bat_key];lp=-.5*((z.log_stature.to_numpy()[:,None]-means[None,:])/sc.stature_sigma)**2
        if mode=='dual':lp-=.5*((z.log_width.to_numpy()[:,None]-width[None,:])/sc.width_sigma)**2
        w=z.weight.to_numpy()[:,None]*np.exp(lp)
        upper=1-ndtr((np.log(r.rh99/2)-np.log(.8*z.h.to_numpy()))/z.sigma.to_numpy())
        matrix.append(upper@w/w.sum(axis=0))
    A=np.array(matrix);rec=np.searchsorted(bats,q.bat_key);truth=A[np.arange(len(q)),rec];assert np.allclose(truth,q.oracle_external_diet)
    ob,cov=calc(q,truth)
    loo=[calc(q.loc[q.bat_key.ne(s)],truth[q.bat_key.ne(s)])[0][0] for s in bats]
    print('\nORACLE',mode,cohort,'N',len(q),'species',nn,'forests',q.forest.nunique(),'non-singleton',q.groupby('forest').size().gt(1).sum(),'slope',ob[0],'LOSO',min(loo),max(loo))
    perms=np.stack([rng.permutation(nn) for _ in range(19999)])
    def evaluate(perms,exact=False):
        pp=A[np.arange(len(q))[:,None],perms[:,rec].T];b,c=calc(q,pp)
        n=len(perms)+int(not exact);one=int(not exact)
        rows.append(dict(mode=mode,cohort=cohort,n_rows=len(q),species=nn,forests=q.forest.nunique(),contrast_forests=q.groupby('forest').size().gt(1).sum(),observed_beta=ob[0],loso_min=min(loo),loso_max=max(loo),test='exact_within_genus' if exact else 'all_species_MC',n_permutations=len(perms),p_slope_one=(np.sum(b>=ob[0]-1e-12)+one)/n,p_slope_two=(np.sum(abs(b)>=abs(ob[0])-1e-12)+one)/n,p_cov_one=(np.sum(c>=cov[0]-1e-12)+one)/n,p_cov_two=(np.sum(abs(c)>=abs(cov[0])-1e-12)+one)/n))
        print('  permutations',len(perms),'slope P one/two:',*((np.sum(test)+int(not exact))/(len(perms)+int(not exact)) for test in [b>=ob[0]-1e-12,abs(b)>=abs(ob[0])-1e-12]),'cov P one/two:',*((np.sum(test)+int(not exact))/(len(perms)+int(not exact)) for test in [c>=cov[0]-1e-12,abs(c)>=abs(cov[0])-1e-12]))
    evaluate(perms)
    groups=[np.flatnonzero(genera==g) for g in np.unique(genera)]
    pp=[]
    for orders in product(*[list(permutations(i)) for i in groups]):
        p=np.arange(nn)
        for i,j in zip(groups,orders):p[i]=j
        pp.append(p)
    evaluate(np.array(pp),True)
pd.DataFrame(rows).to_csv(Path(__file__).resolve().parent/'outputs/diet_centroid_permutation.csv',index=False)
# Same-code paired forest losses; exact random sign-flip of forest-mean delta (illustrative, overlapping LOFO training).
C=pd.read_csv(O/'held_forest_vertical_calibration.csv.gz')
for (mode,panel,cohort),q in C.groupby(['mode','panel','cohort']):
    if panel not in ['presence_union_15km','presence_union_5km']:continue
    w=q[q.model.isin(['base','uniform_resource'])].pivot(index=['forest','bat_key','observed_upper'],columns='model',values='predicted_upper').reset_index().dropna()
    y=w.observed_upper
    loss=lambda p:-(y*np.log(p.clip(1e-8,1-1e-8))+(1-y)*np.log1p(-p.clip(1e-8,1-1e-8)))
    w['gain']=loss(w.base)-loss(w.uniform_resource)
    d=w.groupby('forest').gain.mean().to_numpy()
    sig=np.arange(2**len(d),dtype=np.uint32)[:,None]>>np.arange(len(d),dtype=np.uint32)&1
    nul=(2*sig.astype(float)-1)@d/len(d)
    print('LOFO',mode,panel,cohort,'n',len(w),'F',len(d),'avg',d.mean(),'pos',sum(d>0),'P signflip 2-side',np.mean(np.abs(nul)>=abs(d.mean())-1e-12),'one',np.mean(nul>=d.mean()-1e-12),'wilcoxon',wilcoxon(d).pvalue)
