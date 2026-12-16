from fit import *
from scipy.stats import spearmanr,rankdata
rng=np.random.default_rng(20261216)
def distance(i,j):
    return abs((M[i,0]-M[i,1])-(M[j,0]-M[j,1]))
summary=[];corr=[];ablation=[]
for case in ['main','vouchers2','noMadre','n10']:
    d=pd.read_csv(out/'predictions.csv')
    d=d[(d.case==case)&(d.task=='agreement')].copy()
    g=d.groupby(['a','b'])['observed'].mean().reset_index()
    ii=t.index.get_indexer(g.a);jj=t.index.get_indexer(g.b)
    g['dist']=distance(ii,jj)
    g['same_diet']=np.minimum(F[ii],F[jj]).sum(axis=1)>=.7-1e-10
    med=g.dist.median()
    g['group']=np.where(g.dist<=med,'near','far')
    vals=M[:,0]-M[:,1]
    X=rankdata(g.dist);Y=rankdata(g.observed)
    r=spearmanr(g.dist,g.observed).statistic
    if case=='main':
        g.to_csv(out/'concordance.csv',index=False)
        u=np.union1d(ii,jj)
        z=vals[u][np.argsort(rng.random((19999,len(u))),axis=1)]
        ranks=rankdata(abs(z[:,np.searchsorted(u,ii)]-z[:,np.searchsorted(u,jj)]),axis=1)
        ranks-=ranks.mean(axis=1,keepdims=True)
        null=(ranks@(Y-Y.mean()))/(np.linalg.norm(ranks,axis=1)*np.linalg.norm(Y-Y.mean()))
        for k in sorted(set(g.a)|set(g.b)):
            s=g[(g.a!=k)&(g.b!=k)]
            ablation.append([k,len(s),spearmanr(s.dist,s.observed).statistic])
        print('shuffle',r,(1+sum(abs(null)>=abs(r)-1e-12))/20000,'diet',g.same_diet.sum())
        pd.DataFrame([[r,(1+sum(abs(null)>=abs(r)-1e-12))/20000,*np.quantile(null,[.025,.975])]],columns=['rho','two_sided','lo','hi']).to_csv(out/'stability_shuffle.csv',index=False)
    for name,v in [('all',g),('diet70',g[g.same_diet])]:
        if len(v)>2:
            near=v[v.dist<=med];far=v[v.dist>med]
            corr.append([case,name,len(v),med,spearmanr(v.dist,v.observed).statistic,len(near),near.observed.mean(),len(far),far.observed.mean()])
    # strictly held out both genera and both forests, one predictor
    I,J,S,H,Y,E=map(np.array,zip(*build(case)[1]))
    data=[]
    for l in np.flatnonzero(E):
        omit=[S[l],H[l]];gen=genera[[I[l],J[l]]]
        keep=~np.isin(S,omit)&~np.isin(H,omit)&~np.isin(genera[I],gen)&~np.isin(genera[J],gen)
        if len(np.unique(Y[keep]))<2:continue
        _,idx,cnt=np.unique((I*len(t)+J)[keep],return_inverse=True,return_counts=True)
        w=1/cnt[idx];sd=vals[np.union1d(I[keep],J[keep])].std(ddof=1)
        Z=np.column_stack([np.ones(len(I)),distance(I,J)/sd])
        beta=logit(Z[keep],Y[keep],w,True)
        p=expit(Z[l]@beta);p0=np.average(Y[keep],weights=w)
        data.append([I[l]*len(t)+J[l],(np.log(p/p0) if Y[l] else np.log((1-p)/(1-p0))),beta[1],(p-.5)*(Y[l]-.5)>0,(p0-.5)*(Y[l]-.5)>0])
    h=pd.DataFrame(data,columns=['key','gain','beta','hit','base']).groupby('key').mean()
    summary.append([case,len(data),len(h),*h.mean().values])
for name,rows,cols in [('ratio_cv',summary,'case comparisons pairs log_gain slope hit base'),('ratio_association',corr,'case group pairs median_loggap rho near_n near_agree far_n far_agree'),('stability_drop',ablation,'removed n rho')]:
    tab=pd.DataFrame(rows,columns=cols.split());tab.to_csv(out/(name+'.csv'),index=False)
    print(name,tab.round(3).to_string(index=False))
