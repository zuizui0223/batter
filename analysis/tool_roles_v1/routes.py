"""python3 routes.py : see AMENDMENT.md"""
import os; HERE2=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(HERE2,'run.py')).read().split("O=[]\nfor nm,d in(('MAIN")[0].replace('os.path.dirname(os.path.abspath(__file__))','HERE2',1); exec(src)
def prepd(d): d=d[d.groupby('fid').key.transform('size')>=2].reset_index(drop=True); sp=d.drop_duplicates('key').set_index('key'); return d,sp
SETS={'two routes':lambda f,v,e:[f*(1-e),v*e],'swapped':lambda f,v,e:[v*(1-e),f*e],'shared':lambda f,v,e:[f,v],'finger only':lambda f,v,e:[f],'voice only':lambda f,v,e:[v],'group only':lambda f,v,e:[]}
def run(d,B=499,nm=''):
    d,sp=prepd(d); e=d.echo.values; fi=pd.factorize(d.fid)[0]; si,sk=pd.factorize(d.key); gi=pd.factorize(d.key.str.split('_').str[0])[0]; FE=(fi[:,None]==np.arange(fi.max()+1)).astype(float); y,v=d.y.values,d.v.values
    th=M.fit(y,v,fi,si,np.column_stack([FE,e]))[0]; V=th[1]*(si[:,None]==si)+np.diag(th[2]+v); W=np.linalg.inv(V); Vm=V+1e3*(fi[:,None]==fi); Wm=np.linalg.inv(Vm); w=1/(v+.5); parts=[(gi!=k,np.linalg.inv(Vm[np.ix_(gi!=k,gi!=k)])) for k in range(gi.max()+1)]
    def ev(f,u,name):
        T=SETS[name](f,u,e); X=np.column_stack([np.ones(len(y)),e]+T); C=np.linalg.pinv(X.T@Wm@X); b=C@(X.T@Wm@y); r=y-X@b; ll=-.5*r@Wm@r; P=np.zeros(len(y))
        for tr,Wi in parts: Xt=X[tr]; bb=np.linalg.pinv(Xt.T@Wi@Xt+1e-6*np.eye(X.shape[1]))@(Xt.T@Wi@y[tr]); P[~tr]=X[~tr]@bb
        a=c=0
        for k in range(fi.max()+1):
            m=fi==k
            if m.sum()<3: continue
            ww=w[m]/w[m].sum(); yy=y[m]-(ww*y[m]).sum(); pp=P[m]-(ww*P[m]).sum(); a+=(ww*yy**2).sum(); c+=(ww*(yy-pp)**2).sum()
        return ll,1-c/a
    z=lambda q:((sp[q]-sp[q].mean())/sp[q].std()).reindex(sk).values
    f,u=z('finger'),z('voice'); R_={k:ev(f[si],u[si],k) for k in SETS}; base=R_['group only'][0]; print(f'{nm}: rows {len(d)} units {fi.max()+1} species {len(sk)}'); [print(f'   {k:12s} log-lik gain {R_[k][0]-base:6.2f}  held-genus error removed {R_[k][1]:+.3f}') for k in SETS]
    Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sk]))+1e-6*np.eye(len(sk))); g=np.random.default_rng(1); q=[]
    for _ in range(B): n=Lc@g.standard_normal((len(sk),2)); n=(n-n.mean(0))/n.std(0); a,b=ev(n[si,0],n[si,1],'two routes'),ev(n[si,0],n[si,1],'swapped'); q.append((a[0]-b[0],a[1]-b[1],a[0]-base,a[1]))
    q=np.array(q); o=(R_['two routes'][0]-R_['swapped'][0],R_['two routes'][1]-R_['swapped'][1],R_['two routes'][0]-base,R_['two routes'][1]); P=[(1+(q[:,i]>=o[i]).sum())/(B+1) for i in range(4)]; print('   two routes minus swapped: log-lik %.2f (P %.3f), error %.3f (P %.3f); two routes alone: P %.3f, %.3f'%(o[0],P[0],o[1],P[1],P[2],P[3]),flush=True)
    return dict(sample=nm,species=len(sk),units=fi.max()+1,**{k+' ll':R_[k][0]-base for k in SETS},**{k+' cv':R_[k][1] for k in SETS},P_ll=P[0],P_cv=P[1],P_two_ll=P[2],P_two_cv=P[3])
O=[run(x,499,'captures and recordings'),run(x[x.method=='capture'],499,'captures only'),run(x[x.n>=10],499,'10+ records'),run(x[x['mode']!='animal_glean'],499,'without gleaners')]; pd.DataFrame(O).to_csv(RES+'/routes.csv',index=False)
sp=x.drop_duplicates('key'); print('finger-voice correlation: all %.2f, echo %.2f, other %.2f'%tuple(spearman(a_.finger,a_.voice) for a_ in(sp,sp[sp.echo==1],sp[sp.echo==0]))) if 'spearman' in globals() else None
from scipy.stats import spearmanr
print('finger-voice rank correlation',[(n,round(spearmanr(a_.finger,a_.voice)[0],2),round(spearmanr(a_.finger,a_.voice)[1],3),len(a_)) for n,a_ in(('all',sp),('echo',sp[sp.echo==1]),('other',sp[sp.echo==0]))])
