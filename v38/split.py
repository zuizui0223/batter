from run import *
rng=np.random.default_rng(371800)
B=1999
totals=[];rows=[]
for cut in (5,10):
    sides=[];variations=[];uncorrected=[]
    for key,g in clean[clean.count_total>=cut].groupby('taxon_key'):
        if g.landscape_id.nunique()<2:continue
        groups={}
        for r in g.itertuples():
            n,u=int(r.count_total),int(r.upper_count)
            k=n//2
            h=rng.hypergeometric(u,n-u,k,B)
            assert (h>=0).all() and (u-h<=n-k).all() and (h<=k).all()
            groups.setdefault(r.landscape_id,[]).append((rate(h,k,r.effort_ratio),u-h,n-k,r.effort_ratio))
        ref=np.mean([np.mean([r[0] for r in f],axis=0) for f in groups.values()],axis=0)
        pieces=[];obs=[]
        for f1,f2 in combinations(groups.values(),2):
            values=[];raws=[]
            for _,u,n,r in f1:
                for _,v,m,t in f2:
                    z=u+v
                    E=np.zeros(n+m+1)
                    for s in np.unique(z):E[s]=expected(n,m,int(s),r,t)
                    diff=abs(rate(u,n,r)-rate(v,m,t))
                    values.append(diff-E[z]);raws.append(diff)
            pieces.append(np.mean(values,axis=0));obs.append(np.mean(raws,axis=0))
        side=np.sign(np.round(ref-50,8))
        variation=np.mean(pieces,axis=0)
        sides.append(side);variations.append(variation);uncorrected.append(np.mean(obs,axis=0))
        rows.append(dict(cut=cut,species=key,forests=len(groups),upper=(side>0).mean(),tie=(side==0).mean(),excess=variation.mean()))
    S=np.array(sides)
    for metric,values in [('excess',variations),('raw',uncorrected)]:
        def group(sign):
            w=(S==sign)
            return (w*np.array(values)).sum(axis=0)/w.sum(axis=0)
        upper,lower=group(1),group(-1)
        delta=upper-lower
        totals.append(dict(cut=cut,metric=metric,species=len(S),splits=B,upper=upper.mean(),lower=lower.mean(),mean=delta.mean(),lo=np.quantile(delta,.025),hi=np.quantile(delta,.975),positive=(delta>0).mean()))
save('split',totals);save('split_species',rows)
