"""Contrasts fixed at taxon level. Each group and each ordering is reassigned as a unit."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from samples import *
from itertools import permutations
from functools import lru_cache
from scipy.special import softmax,expit,logit
from scipy.stats import binom,betabinom
from scipy.optimize import least_squares

summary=[];food=[];order=[];omit=[];nulls=[];changes=[];groups=[];scale=[]
@lru_cache(None)
def perms(k):
    return np.array(list(permutations(range(k))),dtype=int)
def summarize(site,d,r,cut,mode):
    a,b=metrics(d,r)
    x,y=pairdiff(a),pairdiff(b)
    s,t=abs(x),abs(y)
    r0,r1=equal_n(d,r)
    summary.append(dict(site=site,cut=cut,mode=mode,species=len(a),pairs=len(x),
             width1=s.mean(),width2=t.mean(),delta=s.mean()-t.mean(),absolute_change=abs(s-t).mean(),
             narrower=np.sum(t<s-1e-10),same_order=np.sum(x*y>1e-10),reversed=np.sum(x*y< -1e-10),
             tied=np.sum(abs(x*y)<=1e-10),matched_n_width1=r0,matched_n_width2=r1,matched_delta=r0-r1))
    if mode=='effort':
        # Post-hoc partition of the total width contrast. Use all pairs as denominator.
        for label,mask in [('same',x*y>1e-10),('reversed',x*y< -1e-10),('tie',abs(x*y)<=1e-10)]:
            if mask.any():
                groups.append(dict(site=site,cut=cut,status=label,pairs=mask.sum(),
                            narrower=(s[mask]>t[mask]+1e-10).sum(),width1=s[mask].mean(),width2=t[mask].mean(),
                            delta=(s[mask]-t[mask]).mean(),contribution=(s[mask]-t[mask]).sum()/len(x)))
        # Within a panel the log effort offset cancels in each pairwise difference.
        for c in [.25,.5,1.]:
            g=width(np.log((d.u+c)/(d.n-d.u+c)).values)
            h=width(np.log((d.v+c)/(d.m-d.v+c)).values)
            scale.append(dict(site=site,cut=cut,add=c,gap_logodds_1=g,gap_logodds_2=h,delta=g-h))
    if mode=='effort' and cut==5:
        for key,i,j in zip(d.index,a,b):
            changes.append(dict(site=site,key=key,first_pct=i,second_pct=j,shift=j-i,
                              fruit=d.loc[key,'fruit'] if site=='Amana' else None,
                              digit_ratio=d.loc[key,'ratio'] if site=='Amana' else None,
                              outside_forests=d.loc[key,'outside_n'] if site=='Amana' else None,
                              outside_pct=d.loc[key,'outside'] if site=='Amana' else None))
    if site!='Amana':return
    for lim in [70,90]:
        ix=np.flatnonzero(d.fruit.notna())
        known=d.iloc[ix].fruit.values
        m=known>=lim
        if m.sum()<2 or m.all():continue
        i,j=np.triu_indices(len(ix),1)
        l,h=abs(pairdiff(a[ix])),abs(pairdiff(b[ix]))
        f=m[i]&m[j]
        def change(mask):return (l-h)[mask].mean()
        obs=change(f)-change(~f)
        sets=np.array([np.isin(np.arange(len(ix)),k) for k in combinations(range(len(ix)),sum(m))])
        u=sets[:,i]&sets[:,j]
        arr=np.array([change(x)-change(~x) for x in u])
        count=int((arr>=obs-1e-9).sum())
        food.append(dict(cut=cut,mode=mode,fruit_min=lim,known=len(ix),heavy=sum(m),pairs=sum(f),rest_pairs=sum(~f),
                         low=l[f].mean(),high=h[f].mean(),shrink=change(f),rest_low=l[~f].mean(),rest_high=h[~f].mean(),
                         rest_shrink=change(~f),excess=obs,as_large=count,assignments=len(arr),p_upper=count/len(arr)))
    for which,cond in [('ratio',d.ratio.notna()),('vouchers2',d.vouchers>=2),('noTonatia',d.ratio.notna()&~d.index.str.startswith('tonatia_')),
                       ('ratio_fruit',d.ratio.notna()&(d.fruit>=70)),('outside',d.outside.notna()),('outside3',d.outside_n>=3)]:
        ix=np.flatnonzero(cond)
        if len(ix)<3:continue
        score=d.iloc[ix]['outside' if which.startswith('outside') else 'ratio'].to_numpy()
        assert len(np.unique(score))==len(score)
        a1,b1=a[ix],b[ix]
        g=np.sign(pairdiff(score))
        l,h=g*pairdiff(a1),g*pairdiff(b1)
        signed=(l-h).mean()
        trials=(np.sign(pairdiff(score[perms(len(score))]))@(pairdiff(a1)-pairdiff(b1)))/len(g)
        assert np.isclose(signed,trials[0])
        acc=lambda x:np.mean(.5+.5*np.sign(np.round(x,10)))
        order.append(dict(cut=cut,mode=mode,which=which,species=len(ix),pairs=len(g),
             width_low=abs(l).mean(),width_high=abs(h).mean(),signed_low=l.mean(),signed_high=h.mean(),delta=signed,
             acc_low=acc(l),acc_high=acc(h),assignments=len(trials),p_upper=(trials>=signed-1e-9).mean(),
             p_two=(abs(trials)>=abs(signed)-1e-9).mean()))
        if mode=='effort' and which in ['ratio','outside']:
            for z in range(len(ix)):
                keep=np.arange(len(ix))!=z
                val=(np.sign(pairdiff(score[keep]))*pairdiff((a1-b1)[keep])).mean()
                omit.append(dict(cut=cut,which=which,removed=d.index[ix[z]],delta=val))

def tables(n,m,U,target):
    # Convolve feasible prefixes, pruning with exact remaining supports.
    lo=np.maximum(U-m,0);hi=np.minimum(U,n)
    order=np.argsort(hi-lo)
    cur=np.empty((1,0),dtype=np.int16)
    rem=np.array([target])
    for pos,j in enumerate(order):
        rest=order[pos+1:]
        amin=np.maximum(lo[j],rem-hi[rest].sum())
        amax=np.minimum(hi[j],rem-lo[rest].sum())
        mult=amax-amin+1
        assert (mult>0).all()
        ix=np.repeat(np.arange(len(cur)),mult)
        start=(mult.cumsum()-mult)[ix]
        add=amin[ix]+np.arange(len(ix))-start
        cur=np.column_stack([cur[ix],add.astype(np.int16)])
        rem=rem[ix]-add
    assert not rem.any()
    return cur[:,np.argsort(order)]

def fit(n,m,U,T):
    active=(U>0)&(U<n+m)
    nn,mm,uu=[x[active] for x in (n,m,U)]
    def residual(z):
        a=nn*expit(z[:-1]);b=mm*expit(z[:-1]+z[-1])
        return np.r_[a+b-uu,a.sum()+n[U==n+m].sum()-T]
    sol=least_squares(residual,np.r_[logit(uu/(nn+mm)),0.],gtol=1e-12,xtol=1e-12,ftol=1e-12)
    assert max(abs(sol.fun))<1e-7
    p=U/(n+m);q=p.copy()
    p[active]=expit(sol.x[:-1]);q[active]=expit(sol.x[:-1]+sol.x[-1])
    return p,q

def mass(n,m,U,T,X,rho):
    p,q=fit(n,m,U,T)
    logw=np.zeros(len(X))
    for j in range(len(n)):
        if U[j]==0 or U[j]==n[j]+m[j]:continue
        k=np.arange(max(0,U[j]-m[j]),min(n[j],U[j])+1)
        def pdf(count,size,mean):
            if rho==0:return binom.logpmf(count,size,.5)
            conc=1/rho-1
            return betabinom.logpmf(count,size,conc*mean,conc*(1-mean))
        vector=pdf(k,n[j],p[j])+pdf(U[j]-k,m[j],q[j])
        logw+=vector[X[:,j]-k[0]]
    return softmax(logw)

def condition(site,d,r,cut):
    n,u,m,v=d[['n','u','m','v']].values.T;U=u+v;T=u.sum()
    X=tables(n,m,U,T)
    pos=np.flatnonzero((X==u).all(1));assert len(pos)==1
    a,b=rate(X,n,r[0]),rate(U-X,m,r[1])
    masses={rho:mass(n,m,U,T,X,rho) for rho in [0,.02,.05,.144]}
    def collect(name,stat):
        obs=stat[pos[0]];idx=np.argsort(stat)
        for rho,w in masses.items():
            lo,hi=stat[idx[np.searchsorted(np.cumsum(w[idx]),[.025,.975])]]
            upper=w[stat>=obs-1e-9].sum();lower=w[stat<=obs+1e-9].sum()
            nulls.append(dict(site=site,cut=cut,tables=len(X),rho=rho,term=name,obs=obs,mean=w@stat,q025=lo,q975=hi,
                              upper=upper,two=min(1,2*min(upper,lower))))
    def change(mask):
        ids=np.flatnonzero(mask)
        return sum(abs(a[:,i]-a[:,j])-abs(b[:,i]-b[:,j]) for i,j in combinations(ids,2))/(len(ids)*(len(ids)-1)/2)
    collect('width1_minus_width2',change(np.ones(len(d),bool)))
    # Re-select stable pairs for every admissible table, including ties as zero contribution.
    stable=np.zeros(len(X));logdiff=np.zeros(len(X))
    aa=np.log((X+.5)/(n-X+.5));bb=np.log((U-X+.5)/(m-(U-X)+.5))
    for i,j in combinations(range(len(d)),2):
        f=a[:,i]-a[:,j];g=b[:,i]-b[:,j]
        stable+=(abs(f)-abs(g))*(f*g>1.e-10)
        logdiff+=abs(aa[:,i]-aa[:,j])-abs(bb[:,i]-bb[:,j])
    pairs=len(d)*(len(d)-1)//2
    collect('same_order_contribution',stable/pairs)
    collect('gap_logodds_0.5',logdiff/pairs)
    if site!='Amana':return
    known=d.fruit.notna().values;fruit=(d.fruit>=70).values
    k=known.sum()*(known.sum()-1)//2;f=fruit.sum()*(fruit.sum()-1)//2
    if f>=1 and f<k:
        sh=change(fruit)
        collect('fruit_only',sh)
        collect('fruit_minus_rest',k*(sh-change(known))/(k-f))
    for name in ['ratio','outside']:
        ix=np.flatnonzero(d[name].notna())
        scores=d.iloc[ix][name].values
        w=np.sign(scores[:,None]-scores).sum(1)/(len(ix)*(len(ix)-1)/2)
        collect(name+'_signed',(a[:,ix]-b[:,ix])@w)
for site,read in [('Amana',amana),('Tai',tai)]:
    for cut in [5,10]:
        d,r=read(cut)
        summarize(site,d,r,cut,'effort')
        summarize(site,d,(1,1),cut,'raw')
        condition(site,d,r,cut)
for label,rows in [('summary',summary),('diet',food),('alignment',order),('deletions',omit),('conditional',nulls),('species',changes),('partition',groups),('logodds',scale)]:
    t=pd.DataFrame(rows)
    t.to_csv(root/(label+'.csv'),index=False)
    if label=='conditional':t=t[t.rho.isin([0,.144])]
    if label=='alignment':t=t[t['mode']=='effort']
    print('Saved',label,len(rows))
