"""python3 two_by_two.py : same insect-eating species, same three landscapes. Finger ratio and call bandwidth against (a) upper-layer share and (b) use of the open side. Is there a division of roles?"""
import numpy as np,pandas as pd; from scipy.stats import rankdata; rng=np.random.default_rng(11)
L=pd.read_csv('results/openness_by_group.csv'); L=L[L.region.isin(['Aargau','Belarus','Italy'])]; D=pd.read_csv('../meta_v1/inputs/surveys.csv'); D=D[D.method=='acoustic'].groupby(['landscape_id','taxon_key']).q.mean()
L['up']=[D.get((dict(Italy='Apennines').get(r,r),s),np.nan) for r,s in zip(L.region,L.species)]
def pooled(X,ycol,V,part=None):
    n=0;W=0
    for r,h in X.groupby('region'):
        if len(h)<4: continue
        i=h.ix.values; y=rankdata(h[ycol]); y=y-y.mean(); x=rankdata(V[:,i],axis=1); x=x-x.mean(1,keepdims=True)
        if part is not None: c=rankdata(h[part]); c=c-c.mean(); y=y-(y@c)/(c@c)*c; x=x-((x@c)/(c@c))[:,None]*c
        z=(x@y)/np.sqrt((x**2).sum(1)*(y@y)); w=max(len(h)-3-(part is not None),1); n=n+w*np.arctanh(np.clip(z,-.97,.97)); W+=w
    return n/W
R=[]
for nm,X in(('all species with openness',L),('species with both height and openness',L.dropna(subset=['up']))):
    X=X.copy(); S=sorted(X.species.unique()); X['ix']=pd.Index(S).get_indexer(X.species); T=X.drop_duplicates('species').set_index('species').loc[S]; b,v=T.lr.values,T.lb.values; P=np.array([rng.permutation(len(S)) for _ in range(9999)]); print(nm,X.groupby('region').size().to_dict(),'species',len(S),'bone-voice rank r',round(np.corrcoef(rankdata(b),rankdata(v))[0,1],2))
    res={}
    for t,x in(('bone',b),('voice',v)):
        for y,part in(('up',None),('response',None),('response','up'),('up','response')):
            if (y=='up' or part=='up') and X.up.isna().any(): continue
            o=pooled(X,y,x[None],part)[0]; nu=pooled(X,y,x[P],part); res[t,y,part]=(o,nu); R.append(dict(set=nm,trait=t,against={'up':'height','response':'open side'}[y]+(f' (removing {"height" if part=="up" else "open side"})' if part else ''),rho=np.tanh(o),p=(1+(abs(nu)>=abs(o)-1e-12).sum())/10000))
    if ('bone','up',None) in res:
        dd=lambda k:(res['bone','up',None][k]-res['voice','up',None][k])-(res['bone','response',None][k]-res['voice','response',None][k]); o,n=dd(0),dd(1); print('division of roles (bone more with height, voice more with open side): z',round(o,2),'P two-sided',(1+(abs(n)>=abs(o)).sum())/10000)
    d=res['voice','response',None]; e=res['bone','response',None]; print('voice minus bone against open side z',round(d[0]-e[0],2),'P',(1+(abs(d[1]-e[1])>=abs(d[0]-e[0])).sum())/10000)
R=pd.DataFrame(R); R=R[R.rho.notna()]; R.to_csv('results/two_by_two.csv',index=False); print(R.round(3).to_string())
