from run import *
rng=np.random.default_rng(371217)
panel=raw.dropna(subset=['AR']).groupby('taxon_key').AR
assert panel.nunique().max()==1
panel=panel.first()
def score(t,key,control,perm=False):
    g=t.dropna(subset=[key])
    if g.genus.nunique()<5 or len(g)<8:return
    x=np.log(g[key].values)
    y=g.excess.values
    Z=np.ones((len(y),1))
    if control:Z=np.column_stack([Z,g.edge])
    Q=np.eye(len(y))-Z@np.linalg.pinv(Z)
    a=Q@x
    coef=a@y/(a@a)*x.std(ddof=1)
    res=Q@y
    cor=(a@res)/np.sqrt((a@a)*(res@res))
    pred0=np.zeros(len(y));pred1=np.zeros(len(y))
    for genus in g.genus.unique():
        test=g.genus.values==genus
        for M,p in [(Z,pred0),(np.column_stack([Z,x]),pred1)]:
            p[test]=M[test]@np.linalg.lstsq(M[~test],y[~test],rcond=None)[0]
    rm=lambda p:np.sqrt(np.mean((p-y)**2))
    outp=dict(species=len(g),genera=g.genus.nunique(),slope_sd=coef,partial_r=cor,rmse0=rm(pred0),rmse1=rm(pred1),gain=1-(rm(pred1)/rm(pred0))**2)
    if perm:
        X=rng.permuted(np.tile(x,(19999,1)),axis=1)@Q
        sim=X@res/np.sqrt((X*X).sum(axis=1)*(res@res))
        outp.update(p=(1+(np.abs(sim)>=abs(cor)-1e-10).sum())/20000)
        for i,(sp,r) in enumerate(g.iterrows()):
            predictions.append(dict(method=method,cut=cut,key=key,control=control,species=sp,genus=r.genus,trait=r[key],obs=y[i],base=pred0[i],plus=pred1[i]))
    return outp
rows=[];predictions=[]
for method,d in [('capture',clean),('acoustic',ac)]:
    b=build(d)
    for cut in [5,10]:
        for drop in ['none']+(sorted(d.landscape_id.unique()) if method=='capture' and cut==5 else []):
            f,t,g=select(b,d,cut,drop)
            t['panel_AR']=panel
            for key in ['ratio','AR','WL','FL','panel_AR']:
                for control in [False,True]:
                    r=score(t,key,control,drop=='none')
                    if r:rows.append(dict(method=method,cut=cut,omit=drop,key=key,control=control,**r))
w=pd.DataFrame(rows)
for _,g in w.query("omit=='none' and key!='panel_AR'").groupby(['method','cut','control']):
    p=g.p.sort_values()
    w.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
save('wing',w);save('predictions',predictions)
