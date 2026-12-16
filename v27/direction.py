"""Contemporaneous signed, abundance-weighted stratification of other species.
Directional prediction: negative near coefficient; stronger than far and at shorter FL.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import expit
from common import archive,clean,rate,out

B=4999
seed=20261216
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
dietcols=list(archive.filter(regex='^det_'))
j=archive.query('joint_JDF==1 and digit_unflagged==1')
t=j[['taxon_key']+cols].drop_duplicates().set_index('taxon_key').sort_index()
diet=archive.query('diet_complete==1')[['taxon_key']+dietcols].drop_duplicates().set_index('taxon_key').sort_index()
assert len(t)==t.index.nunique()==29 and len(j)==142 and len(diet)==diet.index.nunique()==56
D=cdist(t/t.std(),t/t.std())
np.fill_diagonal(D,np.inf)
rank=np.argsort(np.argsort(D,axis=1,kind='stable'),axis=1)
short=t.log_FL.values[:,None]<t.log_FL.values
long=t.log_FL.values[:,None]>t.log_FL.values
overlap=np.minimum(diet.values[:,None,:],diet.values[None,:,:]).sum(-1)
def dummies(s):return pd.get_dummies(s,dtype=float).values
def estimate(case,drop=None,minimum=5,ctx=5,k=3,raw=False,food=False,panel=True,simulation=False,adjusted_weights=False):
    TT=diet if food else t
    b=clean[clean.taxon_key.isin(TT.index)&(clean.count_total>=ctx)&(clean.landscape_id!=drop)].copy()
    b=b.query('diet_complete==1' if food else 'joint_JDF==1 and digit_unflagged==1').reset_index(drop=True)
    # >=3 source forests per focal key. Drop uninformative singleton contexts.
    b['s']=TT.index.get_indexer(b.taxon_key)
    f=b[b.count_total>=minimum]
    f=f[f.groupby('s').landscape_id.transform('nunique')>=3]
    f=f[b.groupby('panel_id').s.transform('size').loc[f.index]>=3]
    while True:
        length=len(f)
        f=f[f.groupby('panel_id').s.transform('size')>=2]
        f=f[f.groupby('s').landscape_id.transform('nunique')>=2]
        if length==len(f):break
    n=b.count_total.values.astype(int)
    r=np.ones(len(b)) if raw else b.effort_ratio.values
    u=b.upper_count.values
    fi=f.index.values
    row,col=np.nonzero((f.panel_id.values[:,None]==b.panel_id.values)&(f.s.values[:,None]!=b.s.values))
    a=f.s.values[row]
    h=b.s.values[col]
    assert (a!=h).all() and (fi[row]!=col).all()
    w=(1/(f.groupby('landscape_id').panel_id.transform('nunique')*f.groupby('panel_id').s.transform('size'))).values
    assert np.allclose(pd.Series(w,index=f.landscape_id).groupby(level=0).sum(),1)
    root=np.sqrt(w)
    X=dummies(f.s)
    if panel:X=np.column_stack([X,dummies(f.panel_id)])
    Z=X*root[:,None]
    Q=(np.eye(len(f))-Z@np.linalg.pinv(Z))*root
    observed=rate(u,n,r)
    key=dict(case=case,drop=drop,rows=len(f),taxa=f.s.nunique(),forests=f.landscape_id.nunique(),panels=f.panel_id.nunique())
    def indicators(order):
        x,y=order[a],order[h]
        if food:
            return np.array([overlap[x,y]>=70,overlap[x,y]<=30]).T
        close=rank[x,y]<k
        far=(rank[x,y]>=len(t)-1-k)&(rank[x,y]<len(t)-1)
        return np.array([close,far,close&short[x,y],close&long[x,y]]).T
    groups=['near','far'] if food else ['near','far','focal_shorter','focal_longer']
    specs=[('near_only',[0]),('near_far',[0,1])]
    if not food:specs.append(('size',[2,3]))
    labels=['near_only','near','far','near_minus_far']+([] if food else ['focal_shorter','focal_longer','short_minus_long'])
    w_edge=n[col]/np.bincount(row,n[col])[row]
    def build(o,amt=w_edge):
        m=indicators(o)
        E=np.zeros((len(f),len(b),m.shape[1]))
        E[row,col,:]=m*amt[:,None]
        return E
    def fit(E,Y,check=False):
        # Y has shape B x source rows. Focal observations never enter their own context.
        S=np.einsum('frg,br->bfg',E,Y*.02-1,optimize=True)
        amount=E.sum(1)
        if check and case=='main':
            x=f[['taxon_key','landscape_id','panel_id']].copy()
            x['upper_pct']=Y[0,fi];x['weight']=w
            for g,name in enumerate(groups):
                x[name+'_share']=amount[:,g]
                x[name+'_signed']=S[0,:,g]
            x.to_csv(out/'direction_rows.csv',index=False)
        ans=[]
        for label,idx in specs:
            # Remove focal and panel intercepts, then adjust unsigned abundance share(s).
            A=Q@amount[:,idx]
            P=Q-A@(np.linalg.pinv(A,rcond=1e-10)@Q) if np.linalg.norm(A)>1e-10 else Q
            sy=Y[:,fi]@P.T
            sx=P@S[:,:,idx]
            det=(sx**2).sum(1)
            if len(idx)==1:
                b0=np.divide((sx[:,:,0]*sy).sum(1),det[:,0],out=np.full(len(Y),np.nan),where=det[:,0]>1e-12)
                ans.append(.1*b0)
            else:
                xx,vv=det.T
                xv=(sx[:,:,0]*sx[:,:,1]).sum(1)
                xt,vt=np.einsum('bfg,bf->gb',sx,sy)
                div=xx*vv-xv*xv
                div=np.where(div>1e-12,div,np.nan)
                bn=.1*(xt*vv-vt*xv)/div
                bf=.1*(vt*xx-xt*xv)/div
                ans.extend([bn,bf,bn-bf])
            if check:
                # Separately reconstruct the weighted least-squares solution including both dummy blocks.
                design=np.column_stack([X,amount[:,idx],S[0][:,idx]])*root[:,None]
                sol=np.linalg.lstsq(design,root*Y[0,fi],rcond=None)[0][-len(idx):]*.1
                data=[ans[-1][0]] if len(idx)==1 else [ans[-3][0],ans[-2][0]]
                if np.isfinite(data).all():assert np.allclose(sol,data,atol=1e-7)
        return np.array(ans).T
    w_obs=w_edge.copy()
    if adjusted_weights:
        size=u+r*(n-u)
        w_obs=size[col]/np.bincount(row,size[col])[row]
    E=build(np.arange(len(TT)),w_obs)
    coef=fit(E,observed[None,:],check=True)[0]
    result=dict(**key,**dict(zip(labels,coef)))
    if drop is not None:deletions.append(result);return
    for g,name in enumerate(groups):
        positive=E[:,:,g].sum(1)>0
        support.append(dict(**key,group=name,nonzero=positive.sum(),exposed_taxa=f[positive].s.nunique(),exposed_forests=f[positive].landscape_id.nunique()))
    fits.append(result)
    if not simulation:return
    assert not adjusted_weights
    def record(test,m):
        for lab,est,trial in zip(labels,coef,m.T):
            v=trial[np.isfinite(trial)]
            if not len(v) or not np.isfinite(est):continue
            nulls.append(dict(**key,term=lab,reference=test,observed=est,valid=len(v),mean=v.mean(),lo=np.quantile(v,.025),hi=np.quantile(v,.975),
                p_lower=(1+(v<=est+1.e-10).sum())/(len(v)+1),p_upper=(1+(v>=est-1.e-10).sum())/(len(v)+1)))
    rng=np.random.default_rng(seed)
    m=np.vstack([fit(build(rng.permutation(len(TT))),observed[None,:]) for _ in range(B)])
    record('shuffle',m)
    s=pd.factorize(b.s)[0]
    lo=np.full(s.max()+1,-22.);hi=-lo
    for _ in range(65):
        mid=(lo+hi)/2
        prob=expit(mid[s]+np.log(r))
        change=np.bincount(s,n*prob-u)>0
        hi=np.where(change,mid,hi);lo=np.where(change,lo,mid)
    prob=prob.clip(1e-7,1-1e-7)
    for rho in [0,.144]:
        rng=np.random.default_rng(seed)
        res=[]
        for i in range(0,B,100):
            shape=(min(B-i,100),len(b))
            pr=prob if not rho else rng.beta(prob*(1/rho-1),(1-prob)*(1/rho-1),size=shape)
            res.append(fit(E,rate(rng.binomial(n,pr,size=shape),n,r)))
        record('binomial' if not rho else 'beta144',np.vstack(res))
fits=[];deletions=[];support=[];nulls=[]
estimate('main',simulation=True)
estimate('n10',minimum=10,ctx=10,simulation=True)
estimate('n10_focal',minimum=10)
estimate('nearest1',k=1)
estimate('nearest5',k=5)
estimate('raw',raw=True)
estimate('effort_weighted',adjusted_weights=True)
estimate('no_panel',panel=False)
estimate('diet',food=True,simulation=True)
for forest in sorted(clean[clean.taxon_key.isin(t.index)].landscape_id.unique()):
    estimate('omit_one',drop=forest)
for label,rows in [('fits',fits),('deletions',deletions),('support',support),('null',nulls)]:
    df=pd.DataFrame(rows)
    df.to_csv(out/('direction_'+label+'.csv'),index=False)
    if label=='fits':print(df.round(3).to_string(index=False))
    elif label=='null': print(df.query("case=='main'").round(4).to_string(index=False))
