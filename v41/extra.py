from run import *
folds=[];rows=[]
for cut in [5,10]:
    g=p[(p.cut==cut)&p.diet.notna()].copy()
    g=g[g.groupby('species').species.transform('size')>=3].copy()
    assert g.groupby('species').size().eq(g.groupby('species').apply(lambda t:len(set(t.A)|set(t.B))*(len(set(t.A)|set(t.B))-1)//2,include_groups=False)).all()
    for m in ['bray','diet']:
        def slope(t):
            W=1/t.groupby('species').species.transform('size')
            Z=t[[m,'excess']]-t.groupby('species')[[m,'excess']].transform('mean')
            return (W*Z[m]*Z.excess).sum()/(W*Z[m]**2).sum()/10
        co=[];gains=[]
        for name in sorted(set(g.A)|set(g.B)):
            mask=(g.A==name)|(g.B==name)
            tr=g[~mask];te=g[mask]
            b=slope(tr)
            mu=tr.groupby('species')[[m,'excess']].mean().loc[te.species]
            err=te.excess.values-mu.excess.values
            adj=err-b*10*(te[m].values-mu[m].values)
            mae=lambda e:pd.Series(abs(e),index=te.species).groupby(level=0).mean().mean()
            gains.append(mae(err)-mae(adj));co.append(b)
            folds.append([cut,m,name,b,mae(err),mae(adj),gains[-1]])
        names=pd.Index(sorted(set(g.A)|set(g.B)))
        perm=np.array([rng.permutation(F.get_indexer(names)) for _ in range(4999)])
        h=matrices[m][S.get_indexer(g.species),perm[:,names.get_indexer(g.A)],perm[:,names.get_indexer(g.B)]]
        assert np.isfinite(h).all()
        for ix in g.groupby('species').indices.values():h[:,ix]-=h[:,ix].mean(1,keepdims=True)
        w=1/g.groupby('species').species.transform('size').values
        sim=(h@(w*g.excess.values))/((h*h)@w)/10
        prob=(1+(abs(sim)>=abs(slope(g))).sum())/5000
        rows.append([cut,m,len(g),g.species.nunique(),slope(g),min(co),max(co),np.mean(gains),sum(x>0 for x in gains),min(gains),max(gains),prob])
df=pd.DataFrame(rows,columns='cut metric pairs species slope min_slope max_slope gain wins min_gain max_gain perm_two'.split())
print(df.round(3).to_string(index=False))
save(df,'common')
save(pd.DataFrame(folds,columns='cut metric forest slope baseline adjusted gain'.split()),'common_folds')
audit=[]
for cut in [5,10]:
    g=p[(p.cut==cut)&p.diet.notna()].copy()
    g=g[g.groupby('species').species.transform('size')>=3].copy()
    for sp,j in g.groupby('species'):
        c=C.drop(columns=sp)
        g.loc[j.index,'size']=abs(np.log(c.sum(1)[j.A].values/c.sum(1)[j.B].values))
        c=c.loc[:,c.columns.isin(food.index)]
        v=c.values/c.sum(axis=1).values[:,None]
        g.loc[j.index,'known']=cdist(v,v,'cityblock')[F.get_indexer(j.A),F.get_indexer(j.B)]/2
    for controls in [['known'],['known','size'],['bray','size']]:
        gains=[];slopes=[]
        for name in sorted(set(g.A)|set(g.B)):
            mask=(g.A==name)|(g.B==name)
            tr=g[~mask];te=g[mask]
            cols=controls+['diet','excess']
            avg=tr.groupby('species')[cols].mean()
            z=tr[cols].values-avg.loc[tr.species].values
            t=te[cols].values-avg.loc[te.species].values
            w=1/np.sqrt(tr.groupby('species').species.transform('size').values)
            errs=[]
            for k in [len(controls),len(controls)+1]:
                b=np.linalg.lstsq(z[:,:k]*w[:,None],z[:,-1]*w,rcond=None)[0]
                errs.append(pd.Series(abs(t[:,-1]-t[:,:k]@b),index=te.species).groupby(level=0).mean().mean())
            gains.append(errs[0]-errs[1]);slopes.append(b[-1]/10)
        audit.append([cut,'+'.join(controls),np.mean(gains),sum(x>0 for x in gains),min(slopes),max(slopes)])
a=pd.DataFrame(audit,columns='cut controls gain wins min_slope max_slope'.split())
print(a.round(3))
save(a,'audit')
