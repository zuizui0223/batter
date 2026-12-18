import sys,base64,io,sqlite3
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import null_space,block_diag,cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.stats import t
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import raw,clean,z,rate
f=np.load(io.BytesIO(base64.decodebytes((p/'tree.b64').read_bytes())))
names=pd.Index(f['names'])
i,j=np.triu_indices(len(names),1)
a=np.zeros((20,len(names),len(names)))
a[:,i,j]=a[:,j,i]=f['v'][f['code']]
C=1-a/a.max((1,2))[:,None,None]
v=np.load(io.BytesIO(z.read('phylogeny_JDF29_verified.npz')))
ix=names.get_indexer(v['names'])
assert min(ix)>=0 and np.array_equal(f['draws'],v['draw_indices'])
np.testing.assert_allclose(C[:,ix][:,:,ix],v['cov_draws'],atol=1e-9)
K=C.mean(0)
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
guild=pd.read_sql("select taxon_key,value from trait_source_values where source='functional' and source_field='guild' and match='exact_archive_key'",db).set_index('taxon_key').value
u=pd.read_csv(p.parent/'v42/coverage.csv',index_col=0)
d=raw.query('count_total>=5 and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0').copy()
d['strict']=d.index.isin(clean.index)
d=d.rename(columns=dict(panel_id='panel',landscape_id='forest',taxon_key='key'))
d['sp']=d.key.map(u.canonical)
d['tree']=d.key.replace({'artibeus_anderseni':'dermanura_anderseni'})
d['ratio']=d.key.map(u.v42)
d['tree_ok']=d.tree.isin(names)
d['diet_ok']=d[['det_inv','det_fruit','det_nect']].notna().all(axis=1)
d['guild']=d.key.map(guild)
d['obs']=rate(d.upper_count,d.count_total,d.effort_ratio)
d['genus']=d.sp.str.split('_').str[0]
d['mode']=d.genus.map({k:v for v,keys in {
'aerial':'cormura eptesicus molossus myotis peropteryx pipistrellus pteronotus saccopteryx tadarida',
'fruit':'ametrida artibeus carollia dermanura mesophylla platyrrhinus ptenochirus rhinophylla sturnira uroderma vampyressa',
'flower':'anoura glossophaga hsunycteris',
'animal':'chrotopterus lophostoma micronycteris tonatia trachops vampyrum',
'mixed':'phyllostomus','blood':'desmodus'}.items() for k in keys.split()})
d.loc[d.guild=='ET','mode']='trawl'
d.loc[~(d.tree_ok & d.ratio.notna()),'mode']=None
d['air']=d['mode'].isin(['aerial','trawl']).astype(float)
d['detail']=d.guild.fillna(d['mode'])
d['fruit']=d.det_fruit/100;d['invert']=d.det_inv/100;d['nectar']=d.det_nect/100
d['other']=d['mode'].isin(['animal','mixed','blood']).astype(float)
d['usable']=d.ratio.notna()&d.tree_ok&d['mode'].notna()
d[['key','sp','tree','tree_ok','ratio','diet_ok','fruit','invert','nectar','guild','mode','detail','usable']].drop_duplicates().to_csv(p/'audit.csv',index=False)
print('screen',len(d),d.sp.nunique(),d.ratio.count(),d.usable.sum())
d=d[d.usable].sort_values(['panel','sp']).copy()
assert not d.duplicated(['panel','sp']).any() and d.groupby('sp').tree.nunique().max()==1
d['logratio']=np.log(d.ratio)
for group in ['mode','detail','genus']:
 d=pd.concat([d,pd.get_dummies(d[group],prefix=group,dtype=float)],axis=1)
diet=['fruit','invert','nectar']
def dummy(k):return [x for x in d if x.startswith(k+'_')]
def rank(b):
 g=b.groupby('panel').obs
 b=b[(g.transform('size')>=2)&(g.transform('nunique')>1)].copy()
 g=b.groupby('panel').obs
 b['y']=(g.rank()-1)/(g.transform('size')-1)-.5
 return b
primary=rank(d[d.diet_ok])
vals=primary.drop_duplicates('sp').logratio
d['S']=(d.logratio-vals.mean())/vals.std()
primary=rank(d[d.diet_ok])
print('scale',vals.std(),primary.groupby(['method','mode']).sp.nunique())
def design(b,cols):
 Q=block_diag(*[null_space(np.ones((1,len(h)))).T for _,h in b.groupby('panel',sort=False)])
 Z=Q@np.eye(len(names))[names.get_indexer(b.tree)]
 X=Q@b[cols].values
 return X,Q@b.y.values,Z
def fit(X,y,Z,K,force=False):
 # Orthogonal basis removes redundant dummy variables and keeps slopes estimable.
 U,s,V=np.linalg.svd(X,full_matrices=False)
 k=(s>1e-8).sum()
 R=V[:k].T/s[:k]
 X=U[:,:k]
 D=[Z@K@Z.T] if force else [Z@K@Z.T,Z@Z.T]
 B=null_space(X.T)
 r=B.T@y
 H=np.array([B.T@x@B for x in D])
 I=np.eye(len(r))
 def obj(h):
    L=cho_factor(I+np.tensordot(h,H,axes=1))
    inv=cho_solve(L,I);w=inv@r
    var=r@w/len(r)
    return (2*np.log(np.diag(L[0])).sum()+len(r)*np.log(var),np.einsum('ij,kij->k',inv-np.outer(w,w)/var,H))
 opt=minimize(obj,[.25]*len(H),jac=True,bounds=[(0,None)]*len(H),method='L-BFGS-B',options={'maxls':60})
 assert opt.success,opt.message
 L=cho_factor(np.eye(len(y))+sum(h*x for h,x in zip(opt.x,D)))
 W=cho_solve(L,X);G=np.linalg.inv(X.T@W)
 beta=G@W.T@y;e=y-X@beta
 var=e@cho_solve(L,e)/len(r)
 return R@beta,np.sqrt(np.diag(R@G@R.T)*var),opt.x*var,var,V[:k].T@V[:k]
models=[];folds=[]
def analyze(label,b,cols,mat=K,cv=False,force=False):
 b=rank(b)
 X,y,Z=design(b,cols+['S'])
 beta,se,vs,eps,P=fit(X,y,Z,mat,force)
 if P[-1,-1]<.99999: raise ValueError(label)
 df=b.forest.nunique()-1
 w=t.ppf(.975,df)*se[-1]
 models.append([label,len(b),b.sp.nunique(),b.forest.nunique(),b.panel.nunique(),beta[-1],beta[-1]-w,beta[-1]+w,2*t.sf(abs(beta[-1]/se[-1]),df),vs[0],vs[-1] if not force else 0,eps])
 if not cv:return
 for forest,test in b.groupby('forest'):
    train=b[b.forest!=forest]
    X,y,Z=design(train,cols+['S'])
    pred=[];valid=[];conditional=[]
    for sub in [cols,cols+['S']]:
        bt,_,vc,noise,proj=fit(X[:,:len(sub)],y,Z,mat)
        A=test[sub].values
        pred.append(A@bt)
        G=vc[0]*mat+vc[1]*np.eye(len(mat))
        resid=y-X[:,:len(sub)]@bt
        blup=G@Z.T@np.linalg.solve(Z@G@Z.T+noise*np.eye(len(Z)),resid)
        conditional.append(A@bt+blup[names.get_indexer(test.tree)])
        valid.append(A@(np.eye(len(sub))-proj))
    test=test.assign(pred0=pred[0],pred1=pred[1],b0=conditional[0],b1=conditional[1])
    for panel,h in test.groupby('panel'):
        i,j=np.triu_indices(len(h),1)
        ix=test.index.get_indexer(h.index)
        y0=h.y.values
        obs=np.sign(y0[i]-y0[j])
        ok=obs!=0
        for L in valid:ok &= np.linalg.norm(L[ix[i]]-L[ix[j]],axis=1)<1e-7
        if not ok.any():continue
        scores=[]
        for col in ['pred0','pred1','b0','b1']:
            x=h[col].values
            delta=x[i]-x[j]
            scores.extend([(.5+.5*obs[ok]*np.sign(np.round(delta[ok],10))).mean(),np.abs(delta[ok]-(y0[i]-y0[j])[ok]).mean()])
        folds.append([label,forest,panel,len(i),ok.sum(),*scores])
base=diet+['air']
analyze('main',primary,base,cv=True)
analyze('no_controls',primary,[])
analyze('diet',primary,diet)
analyze('detailed',primary,diet+dummy('detail'),cv=True)
analyze('broad',d,dummy('detail'),cv=True)
analyze('capture',primary[primary.method=='capture'],base,cv=True)
analyze('strict',primary[primary.strict],base,cv=True)
analyze('n10',primary[primary.count_total>=10],base)
analyze('genus',primary,base+dummy('genus'))
analyze('fruit_only',primary[primary['mode']=='fruit'],diet,cv=True)
analyze('native_guild',primary[primary.guild.notna()],dummy('detail'))
analyze('acoustic',primary[primary.method=='acoustic'],dummy('detail'))
analyze('no_aerial',primary[primary.air==0],diet+dummy('detail'))
analyze('broad_mode',d,dummy('mode'))
analyze('phylo_only',primary,base,force=True)
for k,m in enumerate(C):analyze('tree_'+str(k),primary,base,m)
for k in primary.forest.unique():analyze('drop_'+k,primary[primary.forest!=k],base)
for k in primary.genus.unique():analyze('omit_'+k,primary[primary.genus!=k],base)
m=pd.DataFrame(models,columns='model rows species forests panels beta lo hi p phylo independent residual'.split())
m.to_csv(p/'models.csv',index=False)
print(m.head(11).round(4).to_string(index=False))
for k in ['tree_','drop_','omit_']:print(k,m[m.model.str.startswith(k)].beta.agg(['min','max']))
cv=pd.DataFrame(folds,columns='model forest panel total scored acc0 mae0 acc1 mae1 conditional0 err0 conditional1 err1'.split())
cv.to_csv(p/'folds.csv',index=False)
h=cv.groupby(['model','forest'])[['acc0','mae0','acc1','mae1']].mean()
print(h.groupby(level=0).mean(),cv.groupby('model').scored.sum(),h.groupby(level=0).size())

summary=cv.groupby(['model','forest'])[['acc0','acc1','conditional0','conditional1','mae0','mae1','err0','err1']].mean()
summary.to_csv(p/'forest.csv')
print(summary.groupby(level=0).mean().round(4).to_string())
assert len(primary)==187 and primary.sp.nunique()==33
assert len(C)==20 and np.isfinite(m.beta).all()
