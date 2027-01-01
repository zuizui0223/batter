"""python3 after.py : checks added after the result (see RESULT.md)"""
from data import *; from scipy.stats import spearmanr
o=pd.read_csv('results/surveys_temperature.csv').set_index('forest'); h=H[H.landscape_id.isin(o.index)].copy(); h['T']=h.landscape_id.map(o['T']); k,kk=pd.factorize(h.key); fi,ff=pd.factorize(h.landscape_id); T_=o['T'][ff].values; F=fd.food[kk].values; sh,bm=nulls(F,list(kk),9999)
def st(F,w,mask=None):
    D=np.zeros((len(ff),len(kk))); np.add.at(D,(fi,k),w); 
    if mask is not None: D=D*mask[None]
    ok=D.sum(1)>0; D=D[ok]; m=(D@F.T)/D.sum(1)[:,None]; a=rankdata(m,axis=0); b=rankdata(T_[ok]); a=a-a.mean(0); b=b-b.mean(); return (a*b[:,None]).sum(0)/np.sqrt((a**2).sum(0)*(b**2).sum())
R=[]
for nm,w in(('species equal',np.ones(len(h))),('weighted by captures',h.n.values)):
    v=st(F[None],w)[0]; R.append(dict(test='survey temperature vs mean tree-fruit share, '+nm,rho=v,p_shuffle=P2(v,st(sh,w)),p_tree=P2(v,st(bm,w))))
    g=np.array([x.split('_')[0] for x in kk]); print(nm,'leave a genus out',{q:round(float(st(F[None],w,(g!=q).astype(float))[0]),2) for q in np.unique(g)})
R=pd.DataFrame(R); print(R.round(3).to_string()); R.to_csv('results/after_survey_temperature.csv',index=False)
# ceiling: a species' own height in the other forests
d=H.dropna(subset=['mass']).reset_index(drop=True); d['key']=np.array(d.key.astype(object)); K0=d.key.to_numpy(object); pr=np.zeros(len(d))
for f,i in d.groupby('landscape_id').groups.items():
    r=d[d.landscape_id!=f]; f_,s_=pd.factorize(r.landscape_id)[0],pd.factorize(r.key); q,_=M.fit(r.y.values,r.v.values,f_,s_[0]); V=q[0]*(f_[:,None]==f_)+q[1]*(s_[0][:,None]==s_[0])+np.diag(q[2]+r.v.values); W=np.linalg.inv(V); mu=(W@r.y.values).sum()/W.sum(); al=W@(r.y.values-mu); pr[i]=mu+q[1]*((K0[i][:,None]==K0[(d.landscape_id!=f).to_numpy()][None]).astype(float)@al)
e0=e=0; b=n=0
for f,x in d.assign(p=pr).groupby('landscape_id'):
    if len(x)<3: continue
    w=1/(x.v+.5); y=x.y-np.average(x.y,weights=w); p=x.p-np.average(x.p,weights=w); a0,a1=np.average(y**2,weights=w),np.average((y-p)**2,weights=w); e0+=a0; e+=a1; b+=a1<a0; n+=1
print("own height in other forests: error removed",round(1-e/e0,3),'better',b,'of',n)
# food or climate niche as the predictor of height, same rows, the forest left out / the forest and the genus left out
cs=pd.read_csv('results/species.csv').set_index('key'); d=H[H.key.isin(cs.index)].reset_index(drop=True); d['g']=d.key.str.split('_').str[0]
for q in('temp','rain'): d[q]=d.key.map(cs[q]); d[q]=(d[q]-d[q].mean())/d[q].std()
fi=pd.factorize(d.landscape_id)[0]; si=pd.factorize(d.key)[0]; v0=M.fit(d.y.values,d.v.values,fi,si)[0]; Q=[]
for cols in(['food'],['temp','rain'],['temp'],['rain'],['food','temp','rain']):
    X=np.column_stack([np.ones(len(d))]+[d[x] for x in cols]); v1=M.fit(d.y.values,d.v.values,fi,si,X)[0]; r_=dict(predictor='+'.join(cols),species=d.key.nunique(),species_variance_removed=1-v1[1]/v0[1])
    for known in(True,False):
        pr=np.zeros(len(d))
        for (f,g),i in d.groupby(['landscape_id','g']).groups.items():
            m=((d.landscape_id!=f)&((d.g!=g)|known)).to_numpy(); r=d[m]; XX=X[m]; a_,b_=pd.factorize(r.landscape_id)[0],pd.factorize(r.key)[0]; q=M.fit(r.y.values,r.v.values,a_,b_,XX)[0]; V=q[0]*(a_[:,None]==a_)+q[1]*(b_[:,None]==b_)+np.diag(q[2]+r.v.values); W=np.linalg.inv(V); pr[i]=X[i]@np.linalg.solve(XX.T@W@XX,XX.T@W@r.y.values)
        e0=e=0; b=n=0
        for f,x in d.assign(p=pr).groupby('landscape_id'):
            if len(x)<3: continue
            w=1/(x.v+.5); y=x.y-np.average(x.y,weights=w); p=x.p-np.average(x.p,weights=w); a0,a1=np.average(y**2,weights=w),np.average((y-p)**2,weights=w); e0+=a0; e+=a1; b+=a1<a0; n+=1
        t_='forest' if known else 'forest_genus'; r_[t_+'_removed']=1-e/e0; r_[t_+'_better']=f'{b}/{n}'
    Q.append(r_)
Q=pd.DataFrame(Q); print(Q.round(2).to_string()); Q.to_csv('results/after_food_or_climate.csv',index=False)
# pairs with nearly the same range
sz=Z.sum(0); O=(Z.T.astype(float)@Z)/np.minimum.outer(sz,sz); a,b=np.triu_indices(len(sp),1); u=pd.read_csv('results/species.csv').set_index('key').upper[sp].values; J=(Z.T.astype(float)@Z)/(sz[:,None]+sz[None]-Z.T.astype(float)@Z); q=pd.DataFrame(dict(a=sp[a],b=sp[b],jaccard=J[a,b],diff=np.abs(u[a]-u[b]))).sort_values('diff',ascending=False); print(q[q.jaccard>.6].head(8).round(2).to_string()); q.to_csv('results/pairs.csv',index=False)
c_=pd.read_csv('results/cells.csv.gz'); x=c_[c_.n>=10]; print('cells 10+ species',len(x),'upper',x.rich_up.mean().round(2),'lower',x.rich_lo.mean().round(2),'mean height range',x.up.quantile([.05,.5,.95]).round(3).tolist())
