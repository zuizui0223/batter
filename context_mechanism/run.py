"""Species-level association and environmental stretching; no held-out prediction."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import null_space,cho_factor,cho_solve
from scipy.optimize import minimize,brentq
from scipy.stats import t
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'association_review'))
from review import d,db,names,K
g=pd.read_sql("select landscape_id,foliage_centroid_m as centroid,low_0_10_fraction as low_fraction,pavd_integral as pavd from forest_environment_sources where source='gedi'",db)
b=d[d.method.eq('capture')].merge(g,on='landscape_id',validate='many_to_one')
assert not b.duplicated(['panel_id','tree']).any()
traits=['ratio','plant_diet_fraction']
matched=b[b.ratio.gt(0)&b.plant_diet_fraction.notna()].copy()
excluded=['Pinkaiti','Catuaba','Tolima','PedrasGrandes']
envs=['centroid','low_fraction','pavd']
def eq(x):
    x=np.asarray(x);return (x[:,None]==x[None,:]).astype(float)
def prep(h,rho,env,within=False):
    h=h.copy()
    h=h[h.groupby('panel_id').tree.transform('size')>=2].copy()
    if within:
        # Repeated species across forests only. Iteratively remove singleton panels/species.
        while True:
            n=len(h)
            ok=h.groupby('tree').landscape_id.transform('nunique')>=2
            h=h[ok];h=h[h.groupby('panel_id').tree.transform('size')>=2]
            if len(h)==n:break
    for c in traits:
        if c in h and h[c].notna().all():
            x=np.log(h[c]) if c=='ratio' else h[c]
            v=x[~h.tree.duplicated()]
            h[c+'_z']=(x-v.mean())/v.std()
    e=h.drop_duplicates('landscape_id')[env];h['E']=(h[env]-e.mean())/e.std()
    h['ratio_E']=h.get('ratio_z',np.nan)*h.E;h['diet_E']=h.get('plant_diet_fraction_z',np.nan)*h.E
    X0=pd.get_dummies(h.panel_id,dtype=float).values
    if within:X0=np.column_stack([X0,pd.get_dummies(h.tree,dtype=float).values])
    Q=null_space(X0.T).T
    y=np.log((h.upper_count+.5)/(h.lower_count+.5))-np.log(h.effort_ratio)
    v=(1/(h.upper_count+.5)+1/(h.lower_count+.5))*(1+(h.count_total-1)*rho)
    i=names.get_indexer(h.tree)
    P=K[np.ix_(i,i)];S=eq(h.tree);F=eq(h.tree+'|'+h.landscape_id)
    return h,Q,Q@y.to_numpy(),(Q*v.to_numpy())@Q.T,P,S,F
def gls(y,X,C):
    L=cho_factor(C,check_finite=False);ld=2*np.log(np.diag(L[0])).sum()
    if X.shape[1]:
        W=cho_solve(L,X,check_finite=False);G=X.T@W
        Ginv=np.linalg.inv(G);be=Ginv@(W.T@y);e=y-X@be
        ldX=np.linalg.slogdet(G)[1]
    else:
        Ginv=np.empty((0,0));be=np.empty(0);e=y;ldX=0
    return ld+e@cho_solve(L,e,check_finite=False),ldX,be,Ginv
def optfun(fn,start,bounds):
    r=minimize(fn,start,bounds=bounds,method='L-BFGS-B',options={'maxiter':400,'ftol':1e-10,'maxls':50})
    if not r.success:r=minimize(fn,r.x,bounds=bounds,method='Powell',options={'maxiter':400,'ftol':1e-8})
    if not r.success:raise RuntimeError(r.message)
    return r
def coverage(h):
    return dict(rows=len(h),species=h.tree.nunique(),forests=h.landscape_id.nunique(),panels=h.panel_id.nunique(),repeat_species=int((h.groupby('tree').landscape_id.nunique()>1).sum()))
rows=[];scale=[]
def fit_linear(data,cohort,env,rho,within=False):
    h,Q,y,C,P,S,F=prep(data,rho,env,within)
    cols=['ratio_E','diet_E'] if within else ['ratio_z','plant_diet_fraction_z','ratio_E','diet_E']
    X=Q@h[cols].to_numpy()
    assert np.linalg.matrix_rank(X)==len(cols)
    forest=eq(h.landscape_id)
    slope=forest*(np.outer(h.ratio_z,h.ratio_z)+np.outer(h.plant_diet_fraction_z,h.plant_diet_fraction_z))
    ks=[F,np.eye(len(h)),slope] if within else [P,S,F,np.eye(len(h)),slope]
    # Species-by-panel component included even if zero; only estimable via repeats.
    H=np.stack([Q@a@Q.T for a in ks])
    def f(a):
        o,j,*_=gls(y,X,C+np.einsum('i,ijk->jk',a,H));return o+j
    r=optfun(f,np.repeat(.15,len(ks)),[(0,None)]*len(ks))
    _,_,be,gi=gls(y,X,C+np.einsum('i,ijk->jk',r.x,H));se=np.sqrt(np.diag(gi));crit=t.ppf(.975,h.landscape_id.nunique()-1)
    for c,v,s in zip(cols,be,se):
        rows.append(dict(cohort=cohort,environment=env,rho=rho,model='within_species' if within else 'phylogenetic',term=c,beta=v,se=s,lo=v-crit*s,hi=v+crit*s,**coverage(h),variance_components=';'.join(f'{x:.6f}' for x in r.x)))
def fit_scale(data,cohort,env,rho,withtraits):
    # Common positive multiplier of the entire conserved species template (fixed
    # trait component and species random effects), leaves its ordering intact.
    h,Q,y,C,P,S,F=prep(data,rho,env)
    E=h.E.to_numpy(); Z=h[['ratio_z','plant_diet_fraction_z']].to_numpy() if withtraits else np.empty((len(h),0))
    # Species-by-context residual remains unscaled; may change rank.
    H=np.stack([Q@F@Q.T,Q@Q.T])
    def build(theta,gamma):
        m=np.exp(gamma*E); M=Q*m[None,:]
        V=C+theta[0]*(M@P@M.T)+theta[1]*(M@S@M.T)+np.einsum('i,ijk->jk',theta[2:],H)
        X=M@Z
        return gls(y,X,V)
    def obj(x):return build(x[:4],x[4])[0]
    res=optfun(obj,[.3,.3,.3,.03,0],[(0,None)]*4+[(-1.5,1.5)])
    def profile(gamma):
        r=optfun(lambda th:build(th,gamma)[0],np.maximum(res.x[:4],.001),[(0,None)]*4)
        return r.fun
    gamma=res.x[-1];base=profile(0)
    # Asymptotic profile likelihood interval; weak identifiability/boundaries caveat.
    cutoff=res.fun+3.841459
    def endpoint(bound):
        if profile(bound)<=cutoff:return bound
        return brentq(lambda x:profile(x)-cutoff,min(bound,gamma),max(bound,gamma),xtol=1e-4)
    lo,hi=endpoint(-1.5),endpoint(1.5)
    scale.append(dict(cohort=cohort,environment=env,rho=rho,with_traits=withtraits,gamma=gamma,lo=lo,hi=hi,stretch_per_sd=np.exp(gamma),stretch_lo=np.exp(lo),stretch_hi=np.exp(hi),delta_deviance_null=base-res.fun,profile_bound_hit=lo==-1.5 or hi==1.5,**coverage(h),phylo_var=res.x[0],species_var=res.x[1],species_forest_var=res.x[2],species_panel_var=res.x[3]))
# Main matched data; direct species-level analysis avoids expanding dyads.
for env in envs:
    for rho in [0,.02,.1]:
        for within in [False,True]:fit_linear(matched,'matched',env,rho,within)
        for x,c,w in [(b,'all_GEDI',False),(matched,'matched',True)]:fit_scale(x,c,env,rho,w)
    print('completed',env,flush=True)
for label,x in [('strict',matched[~matched.landscape_id.isin(excluded)]),('n10',matched[matched.count_total>=10])]:
    for rho in [0,.02]:
        for within in [False,True]:fit_linear(x,label,'centroid',rho,within)
        fit_scale(x,label,'centroid',rho,True)
pd.DataFrame(rows).to_csv(p/'trait_context_associations.csv',index=False)
pd.DataFrame(scale).to_csv(p/'conserved_scale_associations.csv',index=False)
# Single-forest deletion sensitivity, not held-out prediction.
for f in sorted(matched.landscape_id.unique()):
    x=matched[matched.landscape_id!=f]
    for within in [False,True]:fit_linear(x,'omit_'+f,'centroid',0,within)
    fit_scale(x,'omit_'+f,'centroid',0,True)
pd.DataFrame(rows).to_csv(p/'trait_context_associations.csv',index=False)
pd.DataFrame(scale).to_csv(p/'conserved_scale_associations.csv',index=False)
matched[['panel_id','landscape_id','tree','lower_count','upper_count','effort_ratio','ratio','plant_diet_fraction']+envs].to_csv(p/'matched_input.csv',index=False)
