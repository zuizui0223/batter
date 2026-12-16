"""Same-pair changes within forests. Run from the repository with Python 3.11+."""
import sys, sqlite3
from pathlib import Path
from itertools import combinations
import pandas as pd
import numpy as np
from scipy.stats import hypergeom,betabinom
from scipy.optimize import brentq
from scipy.special import expit
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v29'))
from samples import amana,tai,metrics,rate,z,raw,clean
from common import archive
rng=np.random.default_rng(2026121631)
B=49999

db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
native=pd.read_sql("select * from native_observations where view_id='amana_capture_annex'",db)
t=pd.read_sql("SELECT taxon_key,source_field,numeric_value FROM trait_source_values WHERE source='digits' and source_flag='ok' and match='exact_archive_key'",db).pivot(index='taxon_key',columns='source_field',values='numeric_value')
db.close()
fields=list(raw.filter(regex='^det_'))
food=raw.loc[raw.diet_complete==1,['taxon_key']+fields].drop_duplicates().set_index('taxon_key')/100
assert food.index.is_unique and np.allclose(food.sum(axis=1),1)
def panel(p):
    if p.endswith('2012'):
        g=archive[(archive.landscape_id=='Madre_Selva')&(archive.condition==p)]
        assert g.effort_ratio.nunique()==1
        return g.set_index('taxon_key')[['count_total','upper_count']].set_axis(['n','u'],axis=1),g.effort_ratio.iloc[0]
    a=native[native.panel_id==p].pivot(index='taxon_original',columns='layer',values='count')
    a.index=a.index.str.lower().str.replace(' ','_',regex=False)
    return pd.DataFrame(dict(n=a.high+a.low,u=a.high)),.3

def contrasts(k):
    yield 'Amana','tf_dry','tf_wet','time',*amana(k)
    yield 'Tai','1996','1997','time',*tai(k)
    for p,q in [('flooded2012','nonflooded2012'),*combinations(['igapo_dry','tf_dry','varzea_dry'],2)]:
        a,r=panel(p)
        b,s=panel(q)
        d=a.join(b.set_axis(['m','v'],axis=1),how='inner').astype(int)
        yield ('Madre_Selva' if p.endswith('2012') else 'Amana'),p,q,'habitat',d[(d.n>=k)&(d.m>=k)],(r,s)

def weights(d,rho):
    n,u,m,v=d[['n','u','m','v']].values.astype(int).T
    # For the sensitivity, fit common log odds shift by matching both margins.
    if rho:
        def prob(h):
            def one(a,b,c):
                if c==0 or c==a+b: return (c/(a+b),)*2
                x=brentq(lambda w:a*expit(w)+b*expit(w+h)-c,-70,70)
                return expit(x),expit(x+h)
            return np.array([one(a,b,c) for a,b,c in zip(n,m,u+v)])
        h=brentq(lambda h:n@prob(h)[:,0]-u.sum(),-30,30)
        fit=prob(h)
    result=[]
    for i,(a,b,c) in enumerate(zip(n,m,u+v)):
        x=np.arange(min(a,c)+1)
        if not rho or c in (0,a+b):
            w=hypergeom.pmf(x,a+b,c,a)
        else:
            j,l=fit[i]
            f=1/rho-1
            w=betabinom.pmf(x,a,f*j,f*(1-j))*betabinom.pmf(c-x,b,f*l,f*(1-l))
        result.append(w/w.sum())
    return result

def sample(ws,total):
    tail=[np.ones(1)]
    for w in ws[::-1]: tail.insert(0,np.convolve(w,tail[0]))
    rem=np.full(B,total)
    draws=[]
    for w,tau in zip(ws,tail[1:]):
        x=np.arange(len(w))
        a=np.empty(B,int)
        for s in np.unique(rem):
            ok=(s>=x)&(s-x<len(tau))
            w0=w[ok]*tau[s-x[ok]]
            ids=np.where(rem==s)[0]
            a[ids]=rng.choice(x[ok],len(ids),p=w0/w0.sum())
        draws.append(a)
        rem-=a
    assert (rem==0).all()
    return np.array(draws).T

def exact(w,t,s,a,b,r,obs):
    x=np.arange(len(w))
    x=x[(x<=s)&(s-x<len(t))]
    y=s-x
    pm=w[x]*t[y]
    g=abs(rate(x,a.n,r[0])-rate(y,b.n,r[0]))
    h=abs(rate(a.u+a.v-x,a.m,r[1])-rate(b.u+b.v-y,b.m,r[1]))
    return pm[abs(h-g)>=obs-1e-9].sum()/pm.sum()

def tail(x,y):
    return (1+(x>=y-1e-9).sum())/(len(x)+1)

pairs=[]; totals=[]; traits=[]; drops=[]; inputs=[]
for k in [5,10]:
    for forest,p,q,family,d,r in contrasts(k):
        meta=dict(forest=forest,p=p,q=q,family=family,cut=k)
        print(meta,len(d))
        if len(d)<2: continue
        d=d[['n','u','m','v']].astype(int)
        ids=d.index.to_numpy()
        a,b=metrics(d,r)
        I,J=np.array(list(combinations(range(len(ids)),2))).T
        g=abs(a[I]-a[J]); h=abs(b[I]-b[J])
        obs=abs(h-g)
        shift=abs((b-a)[I]-(b-a)[J])
        ref=clean[clean.landscape_id!=forest].copy()
        ref['y']=rate(ref.upper_count,ref.count_total,ref.effort_ratio)
        sites=ref.groupby(['taxon_key','landscape_id']).y.mean().groupby(level=0)
        outside=sites.mean().where(sites.size()>=2).reindex(ids).values
        diet=food.reindex(ids).values
        digit=(t.LD3/t.LD5).reindex(ids).values
        for i,name in enumerate(ids):
            inputs.append(dict(**meta,key=name,**d.iloc[i].to_dict(),r1=r[0],r2=r[1],first=a[i],second=b[i],outside=outside[i],digit=digit[i]))
        W=weights(d,0)
        for l,(i,j) in enumerate(zip(I,J)):
            pv=exact(W[i],W[j],d.u.iloc[i]+d.u.iloc[j],d.iloc[i],d.iloc[j],r,obs[l])
            pairs.append(dict(**meta,A=ids[i],B=ids[j],first=g[l],second=h[l],change=h[l]-g[l],shift_diff=shift[l],p_exact=pv))
        sims={'diet':np.minimum(diet[:,None,:],diet[None,:,:]).sum(axis=2)>=.7-1e-10,
              'digit':abs(np.subtract.outer(np.log(digit),np.log(digit)))<=np.log(1.05),
              'outside':abs(np.subtract.outer(outside,outside))<=20}
        subsets=[]
        for name,values in [('diet',diet[:,0]),('digit',digit),('outside',outside)]:
            valid=np.flatnonzero(np.isfinite(values))
            ix=np.where(np.isfinite(values[I])&np.isfinite(values[J]))[0]
            near=sims[name][I[ix],J[ix]]
            info=dict(**meta,trait=name,taxa=len(valid),near=near.sum(),far=(~near).sum())
            traits.append(info)
            if not near.any() or near.all(): continue
            def diff(x): return x[~near].mean()-x[near].mean()
            perm=np.tile(np.arange(len(ids)),(B,1))
            perm[:,valid]=rng.permuted(perm[:,valid],axis=1)
            mask=sims[name][perm[:,I[ix]],perm[:,J[ix]]]
            def label(x):
                near_sum=mask@x
                return tail((x.sum()-near_sum)/(~near).sum()-near_sum/near.sum(),diff(x))
            info.update(near_mean=obs[ix][near].mean(),far_mean=obs[ix][~near].mean(),delta=diff(obs[ix]),p_label=label(obs[ix]),shift_delta=diff(shift[ix]),p_shift_label=label(shift[ix]))
            subsets.append((info,ix,near))
        for rho in [0,.144]:
            X=sample(weights(d,rho),int(d.u.sum()))
            Y=(d.u+d.v).values-X
            assert ((X>=0)&(X<=d.n.values)&(Y>=0)&(Y<=d.m.values)).all()
            A=rate(X,d.n.values,r[0]); C=rate(Y,d.m.values,r[1])
            D=abs(abs(A[:,I]-A[:,J])-abs(C[:,I]-C[:,J]))
            avg=D.mean(axis=1)
            row=dict(**meta,rho=rho,species=len(ids),pairs=len(I),mean_abs=obs.mean(),null_mean=avg.mean(),p_abs=tail(avg,obs.mean()))
            if len(ids)>2:
                leave=[]; null=[]
                for i,key in enumerate(ids):
                    keep=(I!=i)&(J!=i)
                    leave.append(obs[keep].mean())
                    null.append(D[:,keep].mean(axis=1))
                    drops.append(dict(**meta,rho=rho,omit=key,mean_abs=leave[-1],p_fixed=tail(null[-1],leave[-1])))
                row.update(influential=ids[np.argmin(leave)],minimum=min(leave),p_min=tail(np.min(null,axis=0),min(leave)),p_max_drop=tail(avg-np.min(null,axis=0),obs.mean()-min(leave)))
            totals.append(row)
            for info,ix,near in subsets:
                delta=D[:,ix[~near]].mean(axis=1)-D[:,ix[near]].mean(axis=1)
                info['p_margin_'+str(rho)]=tail(delta,info['delta'])
def save(name,rows,groups=None,col=None):
    df=pd.DataFrame(rows)
    if groups:
        for _,sub in df.dropna(subset=[col]).groupby(groups):
            s=sub[col].sort_values()
            df.loc[s.index,col+'_holm']=np.minimum(1,np.maximum.accumulate(s.values*np.arange(len(s),0,-1)))
    df.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
save('pairs',pairs,['family','cut'],'p_exact')
save('traits',traits,['family','cut'],'p_label')
save('summary',totals,['family','cut','rho'],'p_abs')
save('deletions',drops)
save('inputs',inputs)
