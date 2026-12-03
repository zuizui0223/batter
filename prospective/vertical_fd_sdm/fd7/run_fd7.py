"""FD7 joint recorded-species/layer forecasts; archived FD2–6 inputs required."""
from pathlib import Path
import sys,hashlib,json,itertools
import numpy as np,pandas as pd
from scipy.special import logsumexp,expit,logit
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent;ROOT=P.parent;OUT=P/'results';OUT.mkdir(exist_ok=True)
sys.path[:0]=[str(ROOT/'fd2'),str(ROOT)]
import run as base
from vertical_fd import fd
PIN={
'fd2/results/relative_profiles_and_fd.npz':'db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf',
'fd2/results/receipt.json':'e9e559c39e5e3e99f6c5d1af49f8cc9930391a7dcdd54675685fb65f14c04ebd',
'fd3/results/cells.csv':'8586332398c99c259002d2677d9e652e413d61c9d5841cd1a7d000ff97ead024',
'fd4/b4_rows.tsv':'9f1ff6051f08708ce0f41454b8d7c29be16ed9251ce3fd142240cdafb64e255b',
'fd4/results/source_support.csv':'e32b575810217940f672b919ee19bb9d54dc35b9e9cb763c59d4fe809af64513',
'fd5/results/panel_features.csv':'8563e48898a96bf4232b95ed13eefa7b52dcc40eea6e2f942b8af4468cb60959',
'fd6/results/SA_weights.csv':'cb9f07ecd6ef07c18f1ccd5e1ee9f188e07abe21a94adc8237e998d370d73cae',
'fd6/results/receipt.json':'e7d2e26a6fb8e27e3d9708bb3f2df201594100c807618ba085be36f72861363d'}
def sha(p):return hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
for f,h in PIN.items(): assert sha(ROOT/f)==h,f
tr,r,e,tree,dev=base.load_inputs(Path('/mnt/data'))
names,M,meta=base.membership(r,e,tr,tree); names=np.array(names); ix={s:i for i,s in enumerate(names)};cid={int(c):i for i,c in enumerate(meta.cell)}
A=np.load(ROOT/'fd2/results/relative_profiles_and_fd.npz');assert np.array_equal(A['species'],names)
assert A['scenario_names'][2]=='P3_reference';q0=A['q'][2].reshape(len(names),2,8).sum(2);assert (q0>0).all()
Zall=np.log(tr[base.COLS]); Zall=(Zall-Zall.mean())/Zall.std(ddof=0);Z=Zall.loc[names].to_numpy();D=cdist(Z,Z)
F=pd.read_csv(ROOT/'fd5/results/panel_features.csv').query("setting=='primary' and roster=='M'")
rows=pd.read_csv(ROOT/'fd4/b4_rows.tsv',sep='\t'); rows['n']=rows.low+rows.high
W=pd.read_csv(ROOT/'fd6/results/SA_weights.csv');W=W[(W.lam==.1)&W.model.isin(['R0','R1'])]
checks=0;maxerr=0.;maxgrad=0.;maxfdiff=0.;maxalt=0.;fits=0

def check(a,b,tol=1e-9):
 global checks,maxerr
 a=np.asarray(a);b=np.asarray(b);assert np.isfinite(a).all() and np.isfinite(b).all();v=float(np.max(abs(a-b)));checks+=a.size;maxerr=max(maxerr,v);assert v<tol,v

def metric(joint,z,d):
 a=joint.sum(1);v=fd(joint/a[:,None],a,d,z);g=float(a@d@a);w=joint.sum(0);al=sum(joint[:,i]@d@joint[:,i]/w[i] for i in range(2));check([v['gamma'],v['alpha'],v['beta']],[g,al,g-al]);return np.r_[v['beta_fraction'],v['gamma'],v['beta'],v['within'],v['cwm'][1]-v['cwm'][0]]

def observed_metric(g):
 z=Zall.loc[g.species].to_numpy();p=(g.high/g.n).to_numpy();joint=np.c_[1-p,p]/len(g);return metric(joint,z,cdist(z,z))

# support and targets are fixed without outcome selection beyond prior count/stratum rule
panels={}; supp=[]
for setting,mincnt,native in [('primary',5,False),('count10',10,False),('native',5,True)]:
 ps=[]
 for t in F.itertuples():
  if native and not t.native_point_supported:continue
  forest=t.forest;cond=t.condition;ci=cid[int(t.cell)];j=np.flatnonzero(M[ci]);g=rows[(rows.forest==forest)&(rows.condition==cond)&(rows.n>=mincnt)].copy();gm=g[g.species.isin(names[j])].copy()
  if len(gm)<3 or min(gm.low.sum(),gm.high.sum())==0:continue
  g=g.sort_values('species');gm=gm.sort_values('species');k=np.searchsorted(names[j],gm.species.to_numpy());assert np.array_equal(names[j][k],gm.species)
  y=np.zeros((len(j),2));p=(gm.high/gm.n).to_numpy();y[k]=np.c_[1-p,p]/len(gm);check(y.sum(),1.)
  ww={}
  for m in ['R0','R1']:
   w=W[(W.forest==forest)&(W.condition==cond)&(W.model==m)].set_index('species');assert set(w.index)==set(names[j]);ww[m]=w.loc[names[j],'weight'].to_numpy();check(ww[m].sum(),1.)
  if setting=='primary':assert int(t.field_in_map)==len(gm);assert int(t.n)==len(g);assert np.array_equal(np.sort(w.index[w.detected]),np.sort(gm.species))
  ob=observed_metric(gm);full=observed_metric(g)
  if setting=='primary':check(full[0],t.y)
  z=Z[j];dd=D[np.ix_(j,j)];
  ps.append(dict(forest=forest,condition=cond,cell=int(t.cell),block=(int(meta.row[ci])//5,int(meta.col[ci])//5),e=np.array([t.logH,t.logBins]),j=j,k=k,z=z,d=dd,y=y,p=p,weights=ww,observed=ob,full=full,native=bool(t.native_point_supported),g=gm))
  supp.append(dict(setting=setting,forest=forest,condition=cond,cell=int(t.cell),block=str(ps[-1]['block']),native=bool(t.native_point_supported),matched=len(gm),total=len(g),mapped=len(j),captures=int(gm.n.sum()),logH=t.logH,logBins=t.logBins))
 panels[setting]=ps
assert sum(len(p['k']) for p in panels['primary'])==61 and len(panels['primary'])==10 and len(set(p['forest'] for p in panels['primary']))==9
pd.DataFrame(supp).to_csv(OUT/'support.csv',index=False)
MODELS=['J0','J1','J2','J3','F1','F2','F3']; HS={1:3,2:9,3:9};VS={1:4,2:6,3:12}

def design(p,level,mu,sd,baseline):
 z=p['z']; e=(p['e']-mu)/sd; ex=np.broadcast_to(e,(len(z),2)); cross=(z[:,:,None]*ex[:,None,:]).reshape(len(z),6)
 H=z if level==1 else np.c_[z,cross]
 V=np.c_[np.ones(len(z)),z] if level==1 else np.c_[np.ones(len(z)),z,ex] if level==2 else np.c_[np.ones(len(z)),z,ex,cross]
 assert H.shape[1]==HS[level] and V.shape[1]==VS[level]
 return H,V,np.log(p['weights'][baseline]),np.log(q0[p['j']]),p['y']

def prob(b,ds,mode):
 H,V,la,lq,y=ds;n=H.shape[1];a=la+H@b[:n];v=V@b[n:]
 if mode=='J':
  x=a[:,None]+lq+v[:,None]*np.array([-.5,.5]);lp=x-logsumexp(x)
 else:
  a=a-logsumexp(a);eta=lq[:,1]-lq[:,0]+v;lp=a[:,None]+np.c_[-np.logaddexp(0,eta),-np.logaddexp(0,-eta)]
 return lp

def obj(b,ds,w,mode,lam):
 loss=0.;g=np.zeros_like(b)
 for d,ww in zip(ds,w):
  H,V,la,lq,y=d;n=H.shape[1];lp=prob(b,d,mode);pr=np.exp(lp);loss-=ww*np.sum(y*lp);res=pr-y;g[:n]+=ww*H.T@res.sum(1)
  if mode=='J':g[n:]+=ww*V.T@(res@np.array([-.5,.5]))
  else:g[n:]+=ww*V.T@(y.sum(1)*np.exp(lp[:,1]-logsumexp(lp,axis=1))-y[:,1])
 return loss+.5*lam*(b@b),g+lam*b

def trainpredict(train,test,model,lam,baseline,doaudit=False):
 global fits,maxgrad,maxfdiff,maxalt
 assert not ({p['forest'] for p in train}&{p['forest'] for p in test});assert not ({p['block'] for p in train}&{p['block'] for p in test})
 if model=='J0':return [p['weights'][baseline][:,None]*q0[p['j']] for p in test],np.array([])
 level=int(model[1]);mode=model[0]; env=np.array([next(p['e'] for p in train if p['forest']==f) for f in sorted(set(p['forest'] for p in train))]);mu=env.mean(0);sd=env.std(0);sd=np.where(sd>1e-10,sd,1.)
 dt=[design(p,level,mu,sd,baseline) for p in train];de=[design(p,level,mu,sd,baseline) for p in test];fc=pd.Series([p['forest'] for p in train]).value_counts();w=np.array([1/len(fc)/fc[p['forest']] for p in train]);check(w.sum(),1.)
 def fun(b):return obj(b,dt,w,mode,lam)
 b0=np.zeros(HS[level]+VS[level]);opt=minimize(fun,b0,jac=True,method='BFGS',options={'gtol':1e-9,'maxiter':1000});val,grad=fun(opt.x);mg=float(abs(grad).max());maxgrad=max(maxgrad,mg);assert mg<1e-7,(model,opt.message,mg);fits+=1
 if doaudit:
  u=opt.x+np.linspace(-.1,.1,len(b0));I=np.eye(len(b0))*1e-5;num=np.array([(fun(u+v)[0]-fun(u-v)[0])/2e-5 for v in I]);diff=float(abs(num-fun(u)[1]).max());maxfdiff=max(maxfdiff,diff);assert diff<1e-7
  alt=minimize(fun,b0,jac=True,method='L-BFGS-B',options={'gtol':1e-12,'ftol':1e-15,'maxiter':2000});ad=abs(alt.fun-val);maxalt=max(maxalt,ad);assert ad<1e-10
 return [np.exp(prob(opt.x,d,mode)) for d in de],opt.x

# matched held distribution and predictions. Predicted beta uses all map candidates; O diagnostic restricts to observed species and equal weights.
def score(p,joint):
 check(joint.sum(),1.);a=joint.sum(1);q=joint/a[:,None];y=p['y'];k=p['k'];H=-np.sum(y.sum(1)*np.log(a));V=-np.sum(y*np.log(q));L=-np.sum(y*np.log(joint));check(L,H+V)
 m=metric(joint,p['z'],p['d']);sub=q[k]/len(k);c=metric(sub,p['z'][k],p['d'][np.ix_(k,k)]);o=p['observed'];full=p['full']
 return dict(joint_nll=L,horiz_nll=H,vert_nll=V,upper_mae=np.mean(abs(q[k,1]-p['p'])),observed_beta=o[0],full_observed_beta=full[0],predicted_beta=m[0],conditional_beta=c[0],beta_mae=abs(m[0]-o[0]),full_beta_mae=abs(m[0]-full[0]),conditional_beta_mae=abs(c[0]-o[0]),beta_absolute_mae=abs(m[2]-o[2]),gamma_mae=abs(m[1]-o[1]),CWM_MSE=np.mean((m[5:]-o[5:])**2),Rao_MAE=np.mean(abs(m[3:5]-o[3:5])))

scores=[];predrows=[];pairrows=[];withinrows=[];coeff=[]
settings=[('primary','R0',.03),('primary','R0',.1),('primary','R0',.3),('primary','R1',.1),('count10','R0',.1),('native','R0',.1)]
for idx,(setting,baseline,lam) in enumerate(settings):
 if len(sys.argv)>1 and sys.argv[1]!=str(idx):continue
 scores=[];predrows=[];pairrows=[];withinrows=[];coeff=[]
 ps=panels[setting];forests=sorted({p['forest'] for p in ps});
 if len(forests)<4:continue
 for model in MODELS:
  for f in forests:
   te=[p for p in ps if p['forest']==f];blocks={p['block'] for p in te};tra=[p for p in ps if p['forest']!=f and p['block'] not in blocks];assert len(set(p['forest'] for p in tra))>=2
   out,b=trainpredict(tra,te,model,lam,baseline,doaudit=(setting=='primary' and baseline=='R0' and lam==.1 and f==forests[0]))
   coeff.append(dict(setting=setting,baseline=baseline,lam=lam,model=model,forest=f,train_forests=';'.join(sorted(set(p['forest'] for p in tra))),parameters=json.dumps(b.tolist())))
   for p,joint in zip(te,out):
    sc=score(p,joint);scores.append(dict(setting=setting,baseline=baseline,lam=lam,model=model,forest=f,condition=p['condition'],train_forests=len(set(a['forest'] for a in tra)),**sc))
    if setting=='primary' and baseline=='R0' and lam==.1:
     for i,s in enumerate(names[p['j']]):predrows.append(dict(model=model,forest=f,condition=p['condition'],species=s,p_low=joint[i,0],p_high=joint[i,1],obs_low=p['y'][i,0],obs_high=p['y'][i,1]))
  # L2O only at reference penalty and for R0 (each setting); both target forests excluded simultaneously.
  if baseline!='R0' or lam!=.1:continue
  for f,g in itertools.combinations(forests,2):
   te=[p for p in ps if p['forest'] in [f,g]];blocks={p['block'] for p in te};tra=[p for p in ps if p['forest'] not in [f,g] and p['block'] not in blocks];
   if len(set(p['forest'] for p in tra))<2:continue
   out,_=trainpredict(tra,te,model,lam,baseline);beta={};obs={};oq={};pq={}
   for p,joint in zip(te,out):
    sc=score(p,joint);ff=p['forest'];beta.setdefault(ff,[]).append(sc['predicted_beta']);obs.setdefault(ff,[]).append(sc['observed_beta']);
    for i,pp in zip(p['k'],p['p']):
     s=names[p['j'][i]];oq.setdefault((ff,s),[]).append(pp);pq.setdefault((ff,s),[]).append(joint[i,1]/joint[i].sum())
   od=np.mean(obs[g])-np.mean(obs[f]);pdif=np.mean(beta[g])-np.mean(beta[f]);
   if abs(od)>1e-12:pairrows.append(dict(setting=setting,model=model,forest1=f,forest2=g,observed_diff=od,predicted_diff=pdif,concordance=.5 if abs(pdif)<1e-12 else float(np.sign(od)==np.sign(pdif))))
   for s in sorted({s for ff,s in oq if ff==f}&{s for ff,s in oq if ff==g}):
    od=np.mean(oq[(g,s)])-np.mean(oq[(f,s)]);pdif=np.mean(pq[(g,s)])-np.mean(pq[(f,s)]);
    if abs(od)>1e-12:withinrows.append(dict(setting=setting,model=model,forest1=f,forest2=g,species=s,observed_diff=od,predicted_diff=pdif,concordance=.5 if abs(pdif)<1e-12 else float(np.sign(od)==np.sign(pdif))))
 print('done',setting,baseline,lam,flush=True)
 ck=dict(scores=scores,predrows=predrows,pairrows=pairrows,withinrows=withinrows,coeff=coeff,checks=checks,maxerr=maxerr,maxgrad=maxgrad,maxfdiff=maxfdiff,maxalt=maxalt,fits=fits)
 (OUT/f'checkpoint_{idx}.json').write_text(json.dumps(ck));checks=0;maxerr=0.;maxgrad=0.;maxfdiff=0.;maxalt=0.;fits=0
if len(sys.argv)>1 and sys.argv[1]!='aggregate':sys.exit(0)
scores=[];predrows=[];pairrows=[];withinrows=[];coeff=[]
checks=0;maxerr=0.;maxgrad=0.;maxfdiff=0.;maxalt=0.;fits=0
for idx in range(len(settings)):
 ck=json.loads((OUT/f'checkpoint_{idx}.json').read_text());scores+=ck['scores'];predrows+=ck['predrows'];pairrows+=ck['pairrows'];withinrows+=ck['withinrows'];coeff+=ck['coeff'];checks+=ck['checks'];fits+=ck['fits'];maxerr=max(maxerr,ck['maxerr']);maxgrad=max(maxgrad,ck['maxgrad']);maxfdiff=max(maxfdiff,ck['maxfdiff']);maxalt=max(maxalt,ck['maxalt'])
R=pd.DataFrame(scores);R.to_csv(OUT/'panel_scores.csv',index=False);pd.DataFrame(predrows).to_csv(OUT/'primary_predictions.csv',index=False);pd.DataFrame(coeff).to_csv(OUT/'fold_coefficients.csv',index=False)
P2=pd.DataFrame(pairrows);P2.to_csv(OUT/'l2o_pairs.csv',index=False);U=pd.DataFrame(withinrows);U.to_csv(OUT/'l2o_within_species.csv',index=False)
keys=['setting','baseline','lam','model'];metrics=[c for c in R.columns if c not in keys+['forest','condition','train_forests']];Fscore=R.groupby(keys+['forest'],as_index=False)[metrics].mean();Fscore.to_csv(OUT/'forest_scores.csv',index=False)
S=Fscore.groupby(keys)[metrics].mean().reset_index();S['forests']=Fscore.groupby(keys).size().to_numpy();S['rank_concordance']=np.nan;S['within_species_concordance']=np.nan;S['within_pairs']=0
for i,t in S.iterrows():
 if t.baseline=='R0' and t.lam==.1:
  g=P2[(P2.setting==t.setting)&(P2.model==t.model)];u=U[(U.setting==t.setting)&(U.model==t.model)];S.loc[i,'rank_concordance']=g.concordance.mean();S.loc[i,'within_species_concordance']=u.groupby(['forest1','forest2']).concordance.mean().mean();S.loc[i,'within_pairs']=len(u)
S.to_csv(OUT/'summary.csv',index=False)
G=[]
for key,gr in Fscore.groupby(keys[:-1]):
 for metric_name in ['joint_nll','horiz_nll','vert_nll','beta_mae','full_beta_mae','conditional_beta_mae','CWM_MSE']:
  pv=gr.pivot(index='forest',columns='model',values=metric_name)
  for baseline,model in [('J0','J1'),('J1','J2'),('J2','J3'),('J0','J3'),('F2','F3'),('F3','J3')]:
   d=pv[baseline]-pv[model];G.append(dict(zip(keys[:-1],key),base=baseline,model=model,metric=metric_name,gain=d.mean(),wins=int((d>1e-12).sum()),forests=len(d),min_omit=float(min((d.sum()-d)/(len(d)-1)))))
G=pd.DataFrame(G);G.to_csv(OUT/'gains.csv',index=False)
primary=S.query("setting=='primary' and baseline=='R0' and lam==.1").set_index('model');print(primary[['joint_nll','horiz_nll','vert_nll','beta_mae','full_beta_mae','conditional_beta_mae','rank_concordance','within_species_concordance']].to_string())
# FD6 baseline replay uses original all-detected target
fd6=pd.read_csv(ROOT/'fd6/results/SA_summary.csv');
for bm in ['R0','R1']:
 a=S.query("setting=='primary' and model=='J0' and lam==.1 and baseline==@bm").iloc[0]; b=fd6.query("lam==.1 and model==@bm").iloc[0];check([a.full_beta_mae,a.horiz_nll],[b.MAE,b.roster_NLL]);
print('FD6 baseline replay passed');
print('gains',G.query("base=='J2' and model=='J3' and metric in ['joint_nll','vert_nll','beta_mae']").to_string(index=False));
reg=G.query("setting=='primary' and baseline=='R0' and lam==.1 and base=='J2' and model=='J3'");crit=reg[reg.metric.isin(['joint_nll','vert_nll','beta_mae'])];other=G.query("base=='J2' and model=='J3' and metric=='beta_mae' and baseline=='R0'");nreg=F.region.nunique(); ntaxa=len(set(np.concatenate([names[p['j'][p['k']]] for p in panels['primary']]))); gate=bool((crit.gain>0).all() and (crit[crit.metric=='beta_mae'].wins/crit[crit.metric=='beta_mae'].forests>=.75).all() and primary.loc['J3','rank_concordance']>=.60 and (other.gain>0).all() and primary.loc['J3','forests']>=8 and ntaxa>=20 and nreg>=2)
receipt=dict(status='JOINT_CAPTURE_DIAGNOSTIC_NO_GLOBAL_PROMOTION',gate=gate,forest_support={s:dict(forests=len({p['forest'] for p in ps}),panels=len(ps),taxa=len(set(np.concatenate([names[p['j'][p['k']]] for p in ps]))),species_panel_rows=sum(len(p['k']) for p in ps),captures=int(sum(p['g'].n.sum() for p in ps))) for s,ps in panels.items()},regions=1,checks=checks,max_error=maxerr,fits=fits,max_gradient=maxgrad,max_gradient_finite_difference=maxfdiff,max_alternate_objective_error=maxalt,protocol_sha256=sha(P/'PROTOCOL.md'),source_pins=PIN,limits=['Archived field panels; one region; coarse GEDI, not paired observation heights.','Artificial equal-detected-species recorded-label likelihood; mapped unrecorded species not true absence.','No actual occupancy or true height inference.','No held upper fraction or species roster used in map forecast; matched target excludes out-of-map taxa.','No atlas update.'])
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps({k:v for k,v in receipt.items() if k!='source_pins'},indent=2))
