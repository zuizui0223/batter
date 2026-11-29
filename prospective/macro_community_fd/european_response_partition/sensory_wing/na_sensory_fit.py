"""Frozen NA search-phase matched-trait test; input ZIPs are pinned GitHub artifacts."""
import hashlib,io,json,zipfile,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import helmert,solve_triangular
from scipy.special import logsumexp
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
PINS={'batamp-search-phase-admission.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','crane-physical.zip':'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09','batamp-stage-b.zip':'2b1f48d279a1135d0ff69641fc8866a9db6c522488b59607e260a8715ff39e2c'}
def digest(b):return hashlib.sha256(b).hexdigest()
z={}
for n,h in PINS.items():
 b=(D/n).read_bytes();assert digest(b)==h;z[n]=zipfile.ZipFile(io.BytesIO(b));assert z[n].testzip() is None
ad=z['batamp-search-phase-admission.zip'];wz=z['crane-physical.zip'];bz=z['batamp-stage-b.zip']
receipt=json.loads(ad.read('receipt.json'));assert receipt['document_sha256']=='57db901cdf23124ba02355a6b54622ee741c9258707e2400219d9dcb57560f16'
raw=wz.read('primary_LSA_physical.csv');assert digest(raw)=='99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b'
norm=lambda x:' '.join(x.replace('_',' ').split()).casefold()
a=pd.read_csv(io.BytesIO(ad.read('candidate_table.csv')));assert a.shape==(329,8) and a.columns.tolist()==['Suborder','Family','Species','Band','BM','Call  Dur','PF','Ech.T']
a['key']=a.Species.map(norm);assert a.key.is_unique;a=a.set_index('key')
w=pd.read_csv(io.BytesIO(raw));w['key']=w['scientificName.iucn'].map(norm);assert len(w)==280 and w.key.is_unique;w=w.set_index('key')
pts=pd.read_csv(io.BytesIO(bz.read('point.csv')));assert len(pts)==19 and digest(bz.read('point.csv'))=='0ffa63d7e205d3a839cc0075ab80f24afce0376d376ce431c890b6be387f5631'
names=pts.species.tolist();keys=[norm(s) for s in names];assert all(s in w.index for s in keys);assert np.allclose(pts.AR,w.loc[keys,'AR'],rtol=0,atol=1e-10)
archive=np.load(io.BytesIO(bz.read('trees.npz')),allow_pickle=False);assert list(archive['species'])==names;trees=archive['matrices'];assert trees.shape==(20,19,19) and np.allclose(trees,trees.transpose(0,2,1)) and np.allclose(np.diagonal(trees,axis1=1,axis2=2),1)
y=pts.slope.to_numpy();assert abs(y.mean())<1e-7
sel=np.array([i for i,k in enumerate(keys) if k in a.index],int);assert len(sel)>=12 and len({names[i].split()[0] for i in sel})>=6
match=pts.iloc[sel].copy();match['WL']=w.loc[[keys[i] for i in sel],'WL_N_m2'].to_numpy();match['peak']=a.loc[[keys[i] for i in sel],'PF'].to_numpy();match['duration']=a.loc[[keys[i] for i in sel],'Call  Dur'].to_numpy();match['bandwidth']=a.loc[[keys[i] for i in sel],'Band'].to_numpy();assert np.isfinite(match.iloc[:,[1,3,4,5,6]].to_numpy()).all() and (match.iloc[:,[1,3,4,5,6]]>0).all().all()
def nodes(n):
 t,w=np.polynomial.legendre.leggauss(n);return (t+1)/2,w/2
def pred(y,S,traits,trees,tr,te,counts):
 n=len(y);I=np.eye(n);H=helmert(len(tr))@I[tr];D=I[te]-I[tr].mean(axis=0)
 if traits.shape[1]:
  sd=traits[tr].std(axis=0,ddof=1);assert (sd>0).all();X=(traits-traits[tr].mean(0))/sd
 else:X=traits
 XH=H@X;fixed=H@S@H.T+.01*XH@XH.T;cross=.01*(D@X)@XH.T
 L=np.linalg.cholesky(fixed);W=solve_triangular(L,np.eye(len(L)),lower=True);B=W@H;target=B@y;fixed_cross=cross@W.T
 unit=B@B.T;uc=D@B.T;t,tw=nodes(counts[0]);tau=1.4*t;tw=14*tw*np.sqrt(2/np.pi)*np.exp(-.5*(tau/.1)**2);tau2=tau**2
 lam,lw=nodes(counts[1]);lam=lam[:,None,None];logprior=np.log(lw[:,None]*tw[None,:]/len(trees));logs=[];preds=[]
 for K in trees:
  Q=(1-lam)*unit+lam*(B@K@B.T);ev,U=np.linalg.eigh(Q);diag=1+ev[:,None,:]*tau2[None,:,None];assert (diag>0).all()
  yr=np.einsum('lji,j->li',U,target);alpha0=yr[:,None,:]/diag;logs.append((logprior-.5*(np.log(diag).sum(-1)+(yr[:,None,:]*alpha0).sum(-1))).ravel());alpha=np.einsum('lij,ltj->lti',U,alpha0)
  C=(1-lam)*uc+lam*(D@K@B.T);p=np.einsum('lij,ltj->lti',C,alpha)*tau2[None,:,None]+alpha@fixed_cross.T;preds.append(p.reshape(-1,len(te)))
 l=np.concatenate(logs);return np.exp(l-logsumexp(l))@np.concatenate(preds),D@y

def scores(y,S,K,names,traits,models,kind):
 g=np.array([n.split()[0] for n in names]);ids=np.arange(len(y));out=[];delta=0.
 for genus in np.unique(g):
  tr=ids[g!=genus];te=ids[g==genus]
  for m,cols in models.items():
   X=np.log(traits[cols].to_numpy()) if cols else np.empty((len(y),0));p,o=pred(y,S,X,K,tr,te,(42,22))
   if m=='zero':p=np.zeros_like(o)
   else:
    q,_=pred(y,S,X,K,tr,te,(63,33));delta=max(delta,float(np.max(abs(p-q))));p=q
   out.extend({'covariance':kind,'model':m,'genus':genus,'species':names[i],'observed':float(v),'predicted':float(u),'squared_error':float((v-u)**2)} for i,v,u in zip(te,o,p))
 df=pd.DataFrame(out);ms=df.groupby(['model','genus']).squared_error.mean().groupby('model').mean().to_dict();return df,ms,delta
models={'zero':[],'phylogeny':[],'AR':['AR'],'wing':['AR','WL'],'sound':['peak','duration'],'both':['AR','WL','peak','duration'],'sound_bandwidth':['peak','duration','bandwidth'],'both_bandwidth':['AR','WL','peak','duration','bandwidth']}
old={'spatial':{'zero':.30577754739456137,'phylogeny':.3272225719324827,'AR':.33845531925558614},'source':{'zero':.30577754739456137,'phylogeny':.33464421138655637,'AR':.34815287060787836}}
R={'status':'COMPLETE','n_species':len(match),'n_genera':len({n.split()[0] for n in match.species}),'matched':match.species.tolist(),'excluded':[n for i,n in enumerate(names) if i not in sel],'pins':PINS,'document_sha256':receipt['document_sha256'],'results':{}}
allscore=[]
for kind in ['spatial','source']:
 S=pd.read_csv(io.BytesIO(bz.read(kind+'_cov.csv')),index_col=0).loc[names,names].to_numpy();assert np.allclose(S,S.T)
 ds,replay,d=scores(y,S,trees,names,pts,{k:models[k] for k in old[kind]},kind);err=max(abs(replay[k]-v) for k,v in old[kind].items());assert err<1e-6,(kind,replay)
 K=trees[:,sel,:][:,:,sel];ds,ms,d2=scores(y[sel],S[np.ix_(sel,sel)],K,match.species.tolist(),match,models,kind);assert max(d,d2)<1e-4,(kind,d,d2)
 R['results'][kind]={'baseline_replay':replay,'baseline_replay_max_abs':err,'full_roster_quadrature_max_abs':d,'matched_quadrature_max_abs':d2,'MSE':ms,'gains':{f'{m}_vs_{b}':1-ms[m]/ms[b] for m,b in [('sound','wing'),('sound','phylogeny'),('both','wing'),('both','zero'),('both','phylogeny'),('sound_bandwidth','wing'),('both_bandwidth','wing')]},'per_genus_MSE':ds.groupby(['model','genus']).squared_error.mean().unstack().to_dict(orient='index')};allscore.append(ds)
R['primary_pass']=all(all(v['gains'][k]>0 for k in ['sound_vs_wing','sound_vs_phylogeny','both_vs_wing','both_vs_zero']) for v in R['results'].values());(D/'na_sensory_result.json').write_text(json.dumps(R,indent=2)+'\n');pd.concat(allscore).to_csv(D/'na_sensory_cv.csv',index=False);match.to_csv(D/'na_sensory_matched.csv',index=False);print(json.dumps(R,indent=2))
