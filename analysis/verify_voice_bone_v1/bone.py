"""python3 bone.py : part B of PLAN.md. Species level, leaf-nosed bats, position = mean rank inside a survey."""
import os; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1'); exec(open('analyse.py').read().split("B=synth(PH,'bone')")[0]); os.chdir(H); rng=np.random.default_rng(1741)
from scipy.optimize import minimize_scalar; from scipy.stats import t as Tt
X=PH.dropna(subset=['bone']); X=X[X.guild.notna()&(X.guild!='unknown')].copy(); n_=X.groupby(['landscape_id','panel_id']).q.transform('size'); X=X[n_>=4]; X['r']=(X.groupby(['landscape_id','panel_id']).q.rank()-1)/(X.groupby(['landscape_id','panel_id']).q.transform('size')-1)
f=X.groupby(['taxon_key','landscape_id']).agg(r=('r','mean')).reset_index(); u=f.groupby('taxon_key').r.agg(['mean','size']); s=X.drop_duplicates('taxon_key').set_index('taxon_key').loc[u.index]; K=np.array(u.index); C0=cm.cov_of(K); C0=C0/np.diag(C0).mean(); y=u['mean'].values; m=u['size'].values.astype(float); z=lambda v:(v-v.mean())/v.std(); b=z(s.bone.values); g=pd.get_dummies(s.guild).astype(float)
wv=f.groupby('taxon_key').r.var().dropna().mean(); print('species',len(K),'groups',s.guild.value_counts().to_dict(),'within-species variance between forests',round(wv,3))
def gls(Xm,idx=slice(None),reml=False):
    yy=y[idx]; Ci=C0[np.ix_(np.arange(len(K))[idx],np.arange(len(K))[idx])]; mi=m[idx]; n=len(yy); best=None
    # total = s2*(lam*C+(1-lam)*I) + wv/m ; grid over lam and s2
    for lam in np.linspace(0,1,21):
        for s2 in np.geomspace(1e-4,.3,40):
            V=s2*(lam*Ci+(1-lam)*np.eye(n))+np.diag(wv/mi); L_=np.linalg.cholesky(V); A=np.linalg.solve(L_,Xm); e=np.linalg.solve(L_,yy); B,*_=np.linalg.lstsq(A,e,rcond=None); r=e-A@B; ll=-.5*(r@r)-np.log(np.diag(L_)).sum()
            if best is None or ll>best[0]: best=(ll,lam,s2,B,np.linalg.inv(A.T@A),n-Xm.shape[1])
    return best
def show(nm,Xm,names,idx=slice(None)):
    ll,lam,s2,B,V,df=gls(Xm,idx); se=np.sqrt(np.diag(V)); out=[]
    for a,bb,c in zip(names,B,se):
        p=2*Tt.sf(abs(bb/c),df); out.append(dict(model=nm,term=a,b=bb,lo=bb-Tt.ppf(.975,df)*c,hi=bb+Tt.ppf(.975,df)*c,p=p,lam=lam,ll=ll,n=len(y[idx])))
    return out
one=np.ones(len(K)); dg=g.drop(columns='fruit'); R=[]
R+=show('B1 bone',np.c_[one,b],['mean','bone']); R+=show('B1 feeding group',np.c_[one,dg],['fruit (base)']+list(dg)); R+=show('B1 bone + feeding group',np.c_[one,b,dg],['fruit (base)','bone']+list(dg))
fr=(s.guild=='fruit').values; R+=show('B2 fruit-eaters only',np.c_[one[fr],z(s.bone.values[fr])],['mean','bone'],fr); lowf=np.array([k.startswith(('carollia','rhinophylla')) for k in K]); R+=show('B2 fruit-eaters without Carollia and Rhinophylla',np.c_[one[fr&~lowf],z(s.bone.values[fr&~lowf])],['mean','bone'],fr&~lowf); nf=~fr; R+=show('B2 other diets',np.c_[one[nf],z(s.bone.values[nf])],['mean','bone'],nf)
R=pd.DataFrame(R); L2=lambda a:R[R.model==a].ll.iloc[0]; from scipy.stats import chi2; print('adding bone to group: LR P',chi2.sf(2*(L2('B1 bone + feeding group')-L2('B1 feeding group')),1).round(4),'adding group to bone: LR P',chi2.sf(2*(L2('B1 bone + feeding group')-L2('B1 bone')),dg.shape[1]).round(4)); R.to_csv('results/bone_models.csv',index=False); print(R.round(3).to_string())
# B3 independent contrasts from the covariance: build a clustering tree of shared ancestry, contrasts between sister clades
from scipy.cluster.hierarchy import linkage,to_tree; from scipy.spatial.distance import squareform
dd=1-C0/C0.max(); dd=(dd+dd.T)/2; np.fill_diagonal(dd,0); T=to_tree(linkage(squareform(np.clip(dd,0,None),checks=False),'average')); con=[]
def rec(nd):
    if nd.is_leaf(): return y[nd.id],b[nd.id],wv/m[nd.id]*0+.02,nd.pre_order()
    a=rec(nd.left); c=rec(nd.right); va=a[2]+nd.dist-nd.left.dist; vc=c[2]+nd.dist-nd.right.dist; sd=np.sqrt(va+vc); con.append((( a[0]-c[0])/sd,(a[1]-c[1])/sd,len(a[3]),len(c[3]),K[a[3][0]],K[c[3][0]])); w=1/va+1/vc; return (a[0]/va+c[0]/vc)/w,(a[1]/va+c[1]/vc)/w,1/w,a[3]+c[3]
rec(T); c=np.array([(q[0],q[1]) for q in con]); r=(c[:,0]@c[:,1])/np.sqrt((c[:,0]@c[:,0])*(c[:,1]@c[:,1])); nu=np.array([(c[:,0]*rng.choice([-1,1],len(c))@c[:,1])/np.sqrt((c[:,0]@c[:,0])*(c[:,1]@c[:,1])) for _ in range(19999)]); same=(c[:,0]*c[:,1]>0); print('B3 contrasts',len(c),'r through origin',round(r,3),'same direction',same.sum(),'P sign flip',(1+(abs(nu)>=abs(r)).sum())/20000)
for i in np.argsort(-abs(c[:,0]*c[:,1]))[:8]: print('   ',con[i][4],'|',con[i][5],'sizes',con[i][2:4],'position',round(c[i,0],2),'bone',round(c[i,1],2))
pd.DataFrame(con,columns=['position','bone','n_a','n_b','a','b']).to_csv('results/contrasts.csv',index=False)
