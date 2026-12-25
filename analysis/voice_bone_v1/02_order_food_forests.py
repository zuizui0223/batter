from common import *
from scipy.special import betaln
def order(d,label,nb=5000,ref=True):
    d=d[d.groupby('panel_id').taxon_key.transform('size')>=2].reset_index(drop=True); sp=d.taxon_key.values; I,J=dy(d); S=np.unique(sp); si=pd.Index(S).get_indexer(sp); a=np.minimum(si[I],si[J]); b=np.maximum(si[I],si[J]); fl=np.where(si[I]<si[J],1,-1); F=pd.factorize(d.landscape_id)[0][I]; dk=pd.factorize(a*10000+b)[0]; key=pd.factorize(dk*1000+F)[0]; first=pd.Series(np.arange(len(key))).groupby(key).first().values; D1=dk[first]; nd=dk.max()+1
    def agr(q,full=False):
        s=np.sign(np.round(q[I]-q[J],12))*fl; m=np.sign(np.round(np.bincount(key,s),9)); p=np.bincount(D1,m>0,nd); n=np.bincount(D1,m<0,nd); t=p+n; v=t>=2; r=(p*(p-1)+n*(n-1))[v]/(t*(t-1))[v]; return (r,np.flatnonzero(v)) if full else r.mean()
    q=d.q.values; r,v=agr(q,True); f1=pd.Series(np.arange(len(dk))).groupby(dk).first().values; i1,i2=a[f1][v],b[f1][v]; bs=[]
    for _ in range(nb):
        c=np.bincount(rng.integers(len(S),size=len(S)),minlength=len(S)); w=c[i1]*c[i2]
        if w.sum(): bs.append(np.average(r,weights=w))
    o=dict(set=label,forests=d.landscape_id.nunique(),species=len(np.unique(np.r_[i1,i2])),dyads=len(v),agreement=r.mean()*100,lo=np.quantile(bs,.025)*100,hi=np.quantile(bs,.975)*100)
    if ref:
        Pn,pi=np.unique(d.panel_id,return_inverse=True); u,n,off=d.u.values,d.n.values.astype(float),np.log(d.r.values); ns=len(S)
        def g(x): e=x[si]+x[ns+pi]+off; h=n/(1+np.exp(-e))-u; return (n*np.logaddexp(0,e)-u*e).sum()+.08*(x[:ns]@x[:ns]),np.r_[np.bincount(si,h,ns)+.16*x[:ns],np.bincount(pi,h,len(Pn))]
        x=minimize(g,np.zeros(ns+len(Pn)),jac=True,method='L-BFGS-B').x; p=1/(1+np.exp(-(x[si]+x[ns+pi]+off))); k=19.; sm=[]
        for _ in range(1000): uu=rng.binomial(n.astype(int),rng.beta(np.clip(p*k,1e-6,None),np.clip((1-p)*k,1e-6,None))); sm.append(agr(uu/(uu+d.r.values*(n-uu)))*100)
        o.update(fixed=np.mean(sm),fixed_lo=np.quantile(sm,.025),fixed_hi=np.quantile(sm,.975))
    return o
R=[order(ca,'captures'),order(ca[~ca.landscape_id.isin(bad)],'captures, 4 out'),order(ca[ca.n>=10],'captures n>=10'),order(ac[ac.landscape_id!='Greensboro'],'recordings (with Limousin)',ref=False),order(ac[~ac.landscape_id.isin(['Greensboro','Limousin'])],'recordings, no Limousin')]
O=pd.DataFrame(R); O.to_csv(OUT/'q1_order.csv',index=False); print(O.round(1).to_string())
fm=ca.assign(q=ca.q*100).groupby(['taxon_key','landscape_id']).q.mean(); pv=fm.unstack(0)
for x,y in [('artibeus_lituratus','carollia_perspicillata'),('artibeus_planirostris','carollia_perspicillata'),('phyllostomus_hastatus','phyllostomus_elongatus')]: t=pv[[x,y]].dropna(); print(x,y,int((t[x]>t[y]).sum()),'/',len(t),t.min().round(0).tolist(),t.max().round(0).tolist())
s=fm.groupby('taxon_key').agg(['mean','min','max','size']); print(s[s['size']>=4].round(0).to_string()); print('A. lituratus all',s.loc['artibeus_lituratus'].round(0).tolist())
am=ac[ac.landscape_id!='Greensboro'].assign(q=lambda d:d.q*100).groupby(['taxon_key','landscape_id']).q.mean(); s2=am.groupby('taxon_key').agg(['mean','min','max','size']); s2['band']=np.exp(-ac.groupby('taxon_key').lb.first()); print(s2[s2['size']>=2].round(1).sort_values('mean').to_string())
fm.reset_index().to_csv(OUT/'species_forest_capture.csv',index=False); am.reset_index().to_csv(OUT/'species_forest_acoustic.csv',index=False)
# Q4 food groups
gm=ph.assign(q=ph.q*100).groupby(['g','taxon_key','landscape_id']).q.mean().groupby(['g','taxon_key']).mean().groupby('g').agg(['mean','size']); print(gm.round(1))
p=ph[ph.groupby('panel_id').taxon_key.transform('size')>=2].reset_index(drop=True); I,J=dy(p); gp=np.abs(p.q.values[I]-p.q.values[J])*100; F=pd.factorize(p.landscape_id)[0][I]; S=np.unique(p.taxon_key); si=pd.Index(S).get_indexer(p.taxon_key); G=np.array([p[p.taxon_key==x].g.iloc[0] for x in S]); nF=F.max()+1
def fd(G): s=G[si[I]]==G[si[J]]; a=np.bincount(F,s,nF); b=np.bincount(F,~s,nF); ok=(a>0)&(b>0); return (np.bincount(F,gp*s,nF)[ok]/a[ok]).mean(),(np.bincount(F,gp*~s,nF)[ok]/b[ok]).mean(),ok.sum()
o=fd(G); pm=[(lambda z:z[1]-z[0])(fd(rng.permutation(G))) for _ in range(9999)]; print('Q4 same',round(o[0],1),'different',round(o[1],1),'forests',o[2],'species',len(S),'p two-sided',(1+(np.abs(pm)>=abs(o[1]-o[0])).sum())/10000)
# Q5 variance shares, Neotropical captures
d=ca[~ca.landscape_id.isin(['Makiling','Palanan','Polillo_Sibulan','Tai'])].reset_index(drop=True)
def vc(d):
    y=d.q.values; n=d.n.values.astype(float); pm=(d.u.values+.5)/(n+1); r=d.r.values; q=pm/(pm+r*(1-pm)); sv=(q*(1-q))**2/(pm*(1-pm)*n); A1=pd.get_dummies(d.taxon_key,dtype=float).values; A1=A1@A1.T; A2=pd.get_dummies(d.landscape_id,dtype=float).values; A2=A2@A2.T; o=np.ones(len(y))
    def f(t): L=np.linalg.cholesky(np.exp(t[0])*A1+np.exp(t[1])*A2+np.diag(np.exp(t[2])+sv)); Li=np.linalg.solve(L,np.c_[y,o]); xx=Li[:,1]@Li[:,1]; m=(Li[:,1]@Li[:,0])/xx; r=Li[:,0]-m*Li[:,1]; return np.log(np.diag(L)).sum()+.5*np.log(xx)+.5*r@r
    return np.exp(minimize(f,np.log([.06,.01,.02]),method='Nelder-Mead',options=dict(xatol=1e-2,fatol=1e-3,maxiter=300)).x)
z=vc(d); jk=np.array([(lambda z:100*z/z.sum())(vc(d[d.landscape_id!=f].reset_index(drop=True))) for f in d.landscape_id.unique()]); print('Q5 species/forest/interaction',(100*z/z.sum()).round(1),'jackknife',jk.min(0).round(1),jk.max(0).round(1),'forests',d.landscape_id.nunique(),'species',d.taxon_key.nunique())
# composition: species positions from within-panel contrasts of other forests
A=ALL[(ALL.method=='capture')&~ALL.landscape_id.isin(['Makiling','Palanan','Polillo_Sibulan','Tai'])].copy(); A['taxon_key']=A.taxon_key.map(old); A['rate']=A.lower+A.upper/A.r; A['up']=A.upper/A.r; ob=A.groupby('landscape_id').apply(lambda x:x.up.sum()/x.rate.sum()); ex={}; sh={}
for f_ in ob.index:
    t=d[d.landscape_id!=f_]; t=t[t.groupby('panel_id').taxon_key.transform('size')>=2]; Q,qi=np.unique(t.taxon_key,return_inverse=True); Pn,pi=np.unique(t.panel_id,return_inverse=True); u,m,off=t.u.values,t.n.values.astype(float),np.log(t.r.values); ns=len(Q)
    def g(x): e=x[qi]+x[ns+pi]+off; h=m/(1+np.exp(-e))-u; return (m*np.logaddexp(0,e)-u*e).sum()+.08*(x[:ns]@x[:ns]),np.r_[np.bincount(qi,h,ns)+.16*x[:ns],np.bincount(pi,h,len(Pn))]
    x=minimize(g,np.zeros(ns+len(Pn)),jac=True,method='L-BFGS-B').x; th=pd.Series(x[:ns],Q); ge=th.groupby([k.split('_')[0] for k in Q]).mean(); y=A[A.landscape_id==f_]; v=np.array([th.get(k,ge.get(k.split('_')[0],0.)) for k in y.taxon_key]); ex[f_]=np.average(1/(1+np.exp(-(v+x[ns:].mean()))),weights=y.rate)
ex=pd.Series(ex); print('Q5 composition r',np.corrcoef(ob,ex)[0,1].round(2),'rho',spearmanr(ob,ex).statistic.round(2),'p',spearmanr(ob,ex).pvalue.round(2),'forests',len(ob),'range obs',ob.min().round(2),ob.max().round(2))
print('records captures',int(ca.n.sum()),'recordings',int(ac.n.sum()),'capture species',ca.taxon_key.nunique())
