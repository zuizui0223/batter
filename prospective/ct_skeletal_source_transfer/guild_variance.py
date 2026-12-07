import json, sys
from collections import Counter
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

D=json.load(open(sys.argv[1])); traits=D['traits']; fs=D['fs']; obs=D['obs']
sp=np.array([x[0] for x in obs],int); forest=np.array([x[1] for x in obs],int); l=np.array([x[2] for x in obs]); h=np.array([x[3] for x in obs]); effort=np.array([x[4] for x in obs]); n=l+h
assert len(obs)==100 and len(set(sp))==23 and len(set(forest))==16 and l.sum()==3491 and h.sum()==842
K=np.zeros((len(traits),len(traits)))
for i,row in enumerate(D['Kenc']):
    for j,k in enumerate(row): K[i,j]=K[j,i]=D['Kvalues'][k]
assert np.allclose(np.diag(K),1) and np.linalg.eigvalsh(K).min()>0
r=np.array([[np.log(t[2]),np.log(t[3]),np.log(t[4]),np.log(t[6]/t[5]),np.log(t[7]/t[5]),t[8]/100] for t in traits]); guild=np.array([t[1] for t in traits]); genus=np.array([t[0].split('_')[0] for t in traits]); mult=np.array([Counter(guild)[x]>1 for x in guild]); y=np.log((h+.5)/(l+.5)/effort); v=1/(h+.5)+1/(l+.5)
MODELS={'B':['P','S','F','GF','SF'],'W':['P','S','F','GF','SF','W'],'D':['P','S','F','GF','SF','D'],'WD':['P','S','F','GF','SF','W','D']}
audit={'evaluations':0,'gradient_checks':0,'max_grad_error':0.,'fits':0}

def design(tr,te,cap):
    a=r[np.unique(sp[tr])]; mu=a.mean(0); sd=a.std(0); z=np.divide(r-mu,sd,out=np.zeros_like(r),where=sd>1e-10)
    X=np.c_[np.ones(len(obs)),z[sp]]; keep=[]; q=[]
    for k in range(X.shape[1]):
        w=X[tr,k].copy()
        for qq in q: w-=qq*(qq@w)
        s=np.linalg.norm(w)
        if s>1e-8: keep.append(k); q.append(w/s)
    X=X[:,keep]; F=forest[:,None]==forest; S=sp[:,None]==sp; G=guild[sp][:,None]==guild[sp]; W=z[sp][:,[1,2]]; DD=z[sp][:,[3,4]]
    kernels={'P':K[sp[:,None],sp],'S':S.astype(float),'F':F.astype(float),'GF':(F&G).astype(float),'SF':(F&S).astype(float),'W':F*(W@W.T)/2,'D':F*(DD@DD.T)/2}
    V=v*np.maximum(1,n/cap)
    return tr,te,X,kernels,V

def fit(d,m,starts,check=False):
    tr,te,X,kernels,V=d; names=MODELS[m]; A=np.array([kernels[k][np.ix_(tr,tr)] for k in names]); xt=X[tr]; yt=y[tr]; p=xt.shape[1]; N=len(tr); di=np.diag(V[tr])
    def calc(t,grad=True,detail=False):
        audit['evaluations']+=1
        C=di+np.einsum('i,ijk->jk',t,A); L=cho_factor(C,lower=True,check_finite=False); U=cho_solve(L,xt,check_finite=False); M=cho_factor(xt.T@U,lower=True,check_finite=False); beta=cho_solve(M,U.T@yt,check_finite=False); res=yt-xt@beta; alpha=cho_solve(L,res,check_finite=False)
        val=.5*(2*np.log(np.diag(L[0])).sum()+2*np.log(np.diag(M[0])).sum()+res@alpha+(N-p)*np.log(2*np.pi))
        if detail: return val,L,M,U,beta,alpha
        if not grad:return val
        P=cho_solve(L,np.eye(N),check_finite=False)-U@cho_solve(M,U.T,check_finite=False)-np.outer(alpha,alpha)
        return val,.5*np.einsum('ij,kij->k',P,A)
    if check:
        t=np.full(len(names),.7); _,gr=calc(t)
        for k in range(len(t)):
            plus=t.copy();minus=t.copy();plus[k]+=1e-5;minus[k]-=1e-5;fd=(calc(plus,False)-calc(minus,False))/2e-5;audit['gradient_checks']+=1;audit['max_grad_error']=max(audit['max_grad_error'],abs(fd-gr[k]))
    rs=[]
    for start in starts:
        opt=minimize(calc,np.full(len(names),start),jac=True,bounds=[(0,None)]*len(names),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-8,'maxiter':1000,'maxls':60})
        val,gr=calc(opt.x);pg=np.where(opt.x<=1e-10,np.minimum(gr,0),gr);kkt=float(np.max(np.abs(pg)));rs.append((opt,val,kkt))
    valid=[a for a in rs if a[2]<=1e-4];opt,val,kkt=min(valid or rs,key=lambda x:x[1]);t=opt.x;lat=t*np.diagonal(A,axis1=1,axis2=2).mean(1);audit['fits']+=1
    summ=dict(ok=kkt<=1e-4,n=N,p=p,objective=val,kkt=kkt,theta=dict(zip(names,t)),mean_diag=dict(zip(names,lat)),latent_sum=lat.sum(),gf_share=t[names.index('GF')]/lat.sum(),starts=[dict(value=v,kkt=k,ok=k<=1e-4,steps=int(o.nit),message=str(o.message)) for o,v,k in rs])
    return summ,t,calc(t,detail=True)

def nll(yy,mu,C):
    LL=cho_factor(C,lower=True);e=yy-mu;return .5*(2*np.log(np.diag(LL[0])).sum()+e@cho_solve(LL,e)+len(e)*np.log(2*np.pi))

def predict(d,m,t,detail,ix):
    tr,te,X,kernels,V=d;_,L,M,U,beta,alpha=detail;names=MODELS[m];cross=sum(v*kernels[k][np.ix_(ix,tr)] for k,v in zip(names,t));CC=sum(v*kernels[k][np.ix_(ix,ix)] for k,v in zip(names,t))+np.diag(V[ix]);R=X[ix]-cross@U;mu=X[ix]@beta+cross@alpha;cov=CC-cross@cho_solve(L,cross.T)+R@cho_solve(M,R.T);cov=(cov+cov.T)/2;yy=y[ix];joint=nll(yy,mu,cov)/len(ix); gg=genus[sp[ix]];ss=sp[ix]; anchors=[]
    for g in np.unique(gg):
        T=np.flatnonzero(gg==g);A=np.flatnonzero(gg!=g)
        if len(set(ss[A]))<2 or len(set(gg[A]))<2:continue
        ca=cho_factor(cov[np.ix_(A,A)],lower=True);cross=cov[np.ix_(T,A)];mm=mu[T]+cross@cho_solve(ca,yy[A]-mu[A]);cc=cov[np.ix_(T,T)]-cross@cho_solve(ca,cross.T);loss=nll(yy[T],mm,cc)/len(T);anchors.append(dict(genus=g,rows=len(T),anchor_rows=len(A),loss=loss))
    return dict(joint=joint,anchor=float(np.mean([x['loss'] for x in anchors])) if anchors else None,anchors=anchors)

full={};cv=[]
for name,minimum,cap,multi in [('primary',5,30,False),('n10',10,30,False),('uncapped',5,np.inf,False),('multi',5,30,True)]:
    tr=np.flatnonzero((n>=minimum)&(~np.zeros(len(n),dtype=bool) if not multi else mult[sp])); d=design(tr,np.array([],int),cap);full[name]=dict(rows=len(tr),species=len(set(sp[tr])),forests=len(set(forest[tr])),guilds=len(set(guild[sp[tr]])),models={})
    for m in MODELS:full[name]['models'][m]=fit(d,m,[.3,1],name=='primary')[0]
for fold in range(3):
    tr=np.flatnonzero(forest%3!=fold);te=np.flatnonzero(forest%3==fold);d=design(tr,te,30); ff=dict(fold=fold,training_rows=len(tr),test_rows=len(te),test_forests=[fs[i] for i in sorted(set(forest[te]))],models={})
    for m in MODELS:
        s,t,detail=fit(d,m,[.3]);
        if not s['ok']:s,t,detail=fit(d,m,[1])
        scores=[]
        if s['ok']:
            for f in sorted(set(forest[te])):
                ix=te[forest[te]==f];scores.append(dict(forest=fs[f],rows=len(ix),**predict(d,m,t,detail,ix)))
        ff['models'][m]=dict(fit=s,scores=scores)
    cv.append(ff)
agg={}
for m in MODELS:
    ss=[s for f in cv for s in f['models'][m]['scores']];a=[s for s in ss if s['anchor'] is not None];agg[m]=dict(forests=len(ss),joint=np.mean([s['joint'] for s in ss]) if ss else None,anchor_forests=len(a),anchor=np.mean([s['anchor'] for s in a]) if a else None,anchor_genus_units=sum(len(s['anchors']) for s in a))
result=dict(audit=audit,roster=dict(rows=len(obs),species=len(traits),forests=len(fs),multi_guilds=sorted(set(guild[mult])),guilds=len(set(guild))),full=full,cv=cv,agg=agg)
class Encoder(json.JSONEncoder):
    def default(self,obj):
        if isinstance(obj,np.generic):return obj.item()
        return super().default(obj)
json.dump(result,open(sys.argv[2],'w'),indent=2,cls=Encoder,allow_nan=False)
print(json.dumps({'audit':audit,'full':{k:{'n':v['rows'],'spp':v['species'],'fs':v['forests'],'models':{m:{'ok':z['ok'],'theta':z['theta'],'kkt':z['kkt'],'obj':z['objective'],'gf_share':z['gf_share']} for m,z in v['models'].items()}} for k,v in full.items()},'agg':agg},indent=2,cls=Encoder))
