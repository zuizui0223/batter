from run import *
rng=np.random.default_rng(37127)
b=build(clean)
fs={k:select(b,clean,k,'none') for k in [5,10]}
records=[];wrows=[];inf=[]
for cut,(f,t,_) in fs.items():
    x=t.dropna(subset=['WL'])
    for omit in ['none']+sorted(x.genus.unique()):
        z0=x[x.genus!=omit]
        for control in [0,1]:
            y=z0.excess.to_numpy()
            X=np.column_stack([np.ones(len(y)),np.log(z0.WL)])
            if control:X=np.column_stack([X,z0.edge])
            coef=np.linalg.lstsq(X,y,rcond=None)[0][1]*np.log(z0.WL).std()
            inf.append(dict(cut=cut,omit_genus=omit,control=control,n=len(y),slope_sd=coef))
    g0=t[t.position!=50]
    for label,z0 in [('all_repeat',g0),('stable',g0.loc[g0.index.intersection(f[f.refs>=2].groupby('species').filter(lambda g:g.side.nunique()==1 and g.side.iloc[0]!='unassigned').species.unique())])]:
        print(cut,label,z0.groupby(z0.position>50).excess.agg(['size','mean']))
    for minimum in [1,2]:
        g=f[(f.refs>=minimum)&(f.side!='unassigned')].copy()
        shared=fs[10][1].query('sites>=@minimum+2').index
        stable=g.groupby('species').filter(lambda z:z.side.nunique()==1)
        for key,q in [('main',g),('same_species',g[g.species.isin(shared)]),('stable',stable),('ref10to90',g[g.edge<=40]),('strong_ref',g[g.edge>=10])]:
            if q.side.nunique()!=2:continue
            m=compare(q,minimum)
            q=q.copy()
            q['w']=wt(q)
            q['genus']=q.species.str.split('_').str[0]
            Q=pd.get_dummies(q.genus,dtype=float).to_numpy().T
            draws=rng.multinomial(len(Q),[1/len(Q)]*len(Q),size=19999)
            def mean(side):
                w=q.w.values*(q.side==side).values
                den=draws@(Q@w)
                return np.divide(draws@(Q@(w*q.excess.values)),den,out=np.full(len(den),np.nan),where=den>0)
            sim=mean('upper')-mean('lower')
            records.append(dict(cut=cut,minimum=minimum,sample=key,lo=np.nanquantile(sim,.025),hi=np.nanquantile(sim,.975),**m))
        u=g[g.species.isin(x.index)].copy()
        if u.species.nunique()<5:continue
        u['genus']=u.species.map(t.genus)
        w=wt(u);y=u.excess.values
        wl=np.log(u.species.map(t.WL)).values
        for control in [0,1]:
            Z=np.ones((len(u),1))
            if control:Z=np.column_stack([Z,u.edge,u.side.eq('upper')])
            X=np.column_stack([Z,wl])
            def fit(M,mask):
                return np.linalg.lstsq(M[mask]*np.sqrt(w[mask,None]),y[mask]*np.sqrt(w[mask]),rcond=None)[0]
            coef=fit(X,np.ones(len(u),bool))[-1]*np.log(t.loc[u.species.unique(),'WL']).std()
            pred=[]
            for M in [Z,X]:
                p=np.zeros(len(u))
                for genus in u.genus.unique():
                    test=(u.genus==genus).values
                    p[test]=M[test]@fit(M,~test)
                pred.append(np.average((p-y)**2,weights=w))
            wrows.append(dict(cut=cut,minimum=minimum,control=control,species=u.species.nunique(),genera=u.genus.nunique(),rows=len(u),slope_sd=coef,rmse0=np.sqrt(pred[0]),rmse1=np.sqrt(pred[1]),gain=1-pred[1]/pred[0]))
save('robustness',records);save('external_wing',wrows);save('influence',inf)
