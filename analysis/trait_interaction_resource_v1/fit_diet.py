"""Study-balanced positive-only diet portfolio modelling; unrecorded prey are unlabeled."""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.special import logsumexp
from scipy.optimize import minimize
from scipy.stats import rankdata
P=Path(__file__).parent;ROOT=P.parents[1];V2=P.parent/'macro_resource_sdm_v2';V1=P.parent/'prey_functional_traits_v1'
prey=pd.read_csv(P/'full_candidates.csv.gz').set_index('taxonID').sort_index()
b=pd.read_csv(P/'bat_features.csv.gz').set_index('accepted_key')
B=['mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz'];E=['size_center','forest_center','dispersal_center']
# Candidate pool independent of bat diet labels.
O=pd.get_dummies(prey.order,dtype=float).to_numpy()
F=prey[E].apply(lambda v:(v-v.mean())/v.std()).fillna(0).to_numpy()
X=np.column_stack([O,F]);N=len(prey);keys=prey.index.to_numpy();kindex={k:i for i,k in enumerate(keys)}
diet=pd.read_csv(V2/'diet_links.csv').drop_duplicates(['accepted_key','study','taxonID'])
def study_portfolio(g,unit):
 a=g.drop_duplicates([unit,'taxonID']).copy();a['w']=1/a.groupby(unit).taxonID.transform('size')/a[unit].nunique()
 q=np.zeros(N)
 for k,v in a.groupby('taxonID').w.sum().items():q[kindex[k]]=v
 assert np.isclose(q.sum(),1)
 return q
eligible=diet.groupby('accepted_key').taxonID.nunique()
train_bats=sorted(set(eligible[eligible>=3].index)&set(b.dropna(subset=B+['genus','family']).index))
Q=np.stack([study_portfolio(diet[diet.accepted_key.eq(k)],'study') for k in train_bats])
Bframe=b.loc[train_bats,B];assert len(train_bats)>=20
# Independent source: exact names and nonconflicting order only; equal sample weights.
e=pd.read_csv(V1/'independent_sample_prey_links.csv.gz')
e['sample_id']=e.study+'|'+e['sample'].astype(str)
em=e.merge(prey.reset_index()[['prey','order','taxonID']],on='prey',how='inner',validate='many_to_one')
em=em[em.original_order.isna()|em.original_order.str.casefold().eq(em.order.str.casefold())].copy()
ext=[];extq={}
for k,g in e.groupby('accepted_key'):
 m=em[em.accepted_key.eq(k)]
 complete=k in b.index and b.loc[k,B+['genus','family']].notna().all()
 ext.append([k,len(g),g.prey.nunique(),g.sample_id.nunique(),len(m),m.prey.nunique(),m.sample_id.nunique(),complete])
 if complete and len(m)>0:extq[k]=study_portfolio(m,'sample_id')
pd.DataFrame(ext,columns=['bat','all_rows','all_prey','all_samples','matched_rows','matched_prey','matched_samples','joint_traits_complete']).to_csv(P/'external_coverage.csv',index=False)
pd.DataFrame({'bat':train_bats,'genus':b.loc[train_bats,'genus'].values,'family':b.loc[train_bats,'family'].values,'prey':eligible.loc[train_bats].values}).to_csv(P/'training_eligibility.csv',index=False)
arms={'prior':([],False),'generic':([],False),'order_joint':(list(range(5)),True),'mass_full':([0],False),'digits_full':([0,1,2],False),'acoustic_full':([0,3,4],False),'joint_full':(list(range(5)),False)}
# Structured softmax: no dense bat × prey × feature tensor.
def train_models(trainidx,test_bats):
 trq=Q[trainidx];n=len(trq);assert n>=10
 prior=(trq.sum(axis=0)+1/N)/(n+1);prior/=prior.sum();lp=np.log(prior)
 bt=Bframe.iloc[trainidx].to_numpy();mu=bt.mean(axis=0);sd=bt.std(axis=0);sd[sd<1e-10]=1
 z=(bt-mu)/sd;zt=(b.loc[test_bats,B].to_numpy()-mu)/sd
 pred={};audit=[];coef=[];penalty=.2
 for arm,(ix,orderonly) in arms.items():
  if arm=='prior':pred[arm]=np.tile(prior,(len(test_bats),1));continue
  W=O if orderonly else X;Z=z[:,ix];ZT=zt[:,ix];nmain=X.shape[1];D=W.shape[1]
  def score(v,z):
   s=lp[None,:]+(X@v[:nmain])[None,:]
   if ix:s=s+z@v[nmain:].reshape(len(ix),D)@W.T
   else:s=np.tile(s,(len(z),1))
   return s
  def objective(v):
   s=score(v,Z);logp=s-logsumexp(s,axis=1,keepdims=True);err=(np.exp(logp)-trq)/n
   loss=-np.sum(trq*logp)/n+penalty*.5*np.dot(v,v)
   grad=err.sum(axis=0)@X
   if ix:grad=np.r_[grad,(Z.T@err@W).ravel()]
   return loss,grad+penalty*v
  q=minimize(objective,np.zeros(nmain+len(ix)*D),jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-11,'gtol':1e-7})
  assert q.success,(arm,q.message)
  s=score(q.x,ZT);pred[arm]=np.exp(s-logsumexp(s,axis=1,keepdims=True))
  audit.append((arm,int(q.nit),float(q.fun),float(np.max(np.abs(q.jac)))))
  coef.append({'arm':arm,'bat_features':[B[i] for i in ix],'order_only':orderonly,'coef':q.x.tolist(),'mu':mu.tolist(),'sd':sd.tolist()})
 return pred,audit,coef,trq.sum(axis=0)>0
orders=prey.order.to_numpy();order_masks={o:orders==o for o in sorted(set(orders))}
def topmass(p,q,k):
 threshold=np.partition(p,-k)[-k];above=p>threshold;tie=p==threshold
 return float(q[above].sum()+q[tie].sum()*(k-above.sum())/tie.sum())
def metric(p,q,seen):
 p=np.clip(p,1e-300,1);assert np.isclose(p.sum(),1);r=rankdata(-p,method='average')
 wp=np.zeros(N)
 within=0.
 for o,mask in order_masks.items():
  wp[mask]=1-(rankdata(-p[mask],method='average')-1)/max(1,mask.sum()-1)
  within-=np.dot(q[mask],np.log(p[mask]/p[mask].sum()))
 novel=~seen;novelmass=q[novel].sum()
 novelpct=np.nan;novelloss=np.nan
 if novelmass>0:
  nr=1-(rankdata(-p[novel],method='average')-1)/max(1,novel.sum()-1)
  novelpct=np.dot(q[novel]/novelmass,nr)
  novelloss=-np.dot(q[novel]/novelmass,np.log(p[novel]/p[novel].sum()))
 return {'logloss':float(-q@np.log(p)),'within_order_logloss':float(within),'rank_pct':float(q@(1-(r-1)/(N-1))),'within_order_rank_pct':float(q@wp),'top20_mass':topmass(p,q,20),'top100_mass':topmass(p,q,100),'novel_observed_mass':float(novelmass),'novel_rank_pct':float(novelpct),'novel_within_logloss':float(novelloss)}
scores=[];positive=[];aud=[];coefficients=[];projected=[];catch_keys=keys[prey.order.eq('Lepidoptera').to_numpy()]
catch_ix=np.array([kindex[x] for x in catch_keys]);map143=pd.read_csv(V2/'prey_candidates.csv').taxonID.to_numpy();ix143=np.array([kindex[k] for k in map143]);cp=[];cpbat=[];cparm=[]
for group in ['genus','family','external_genus']:
 if group=='external_genus':groups=sorted(set(b.loc[list(extq),'genus']));testset=list(extq)
 else:groups=sorted(set(b.loc[train_bats,group]));testset=train_bats
 for g in groups:
  col='genus' if group=='external_genus' else group
  ti=np.where(b.loc[train_bats,col].to_numpy()!=g)[0]
  test=[k for k in testset if b.loc[k,col]==g]
  if len(ti)<10:continue
  preds,aa,co,seen=train_models(ti,test)
  for a,it,obj,grad in aa:aud.append([group,g,a,len(ti),len(test),it,obj,grad])
  coefficients.append({'group':group,'held':g,'train_bats':[train_bats[i] for i in ti],'models':co})
  for j,bat in enumerate(test):
   q=extq[bat] if group=='external_genus' else Q[train_bats.index(bat)]
   for arm,m in preds.items():
    prob=m[j];s=metric(prob,q,seen)
    scores.append({'group':group,'held':g,'bat':bat,'model':arm,'train_bats':len(ti),**s})
    rk=rankdata(-prob,method='average')
    for i in np.flatnonzero(q):positive.append([group,g,bat,arm,int(keys[i]),q[i],prob[i],rk[i],bool(seen[i])])
    if group=='genus':
     retained=prob[ix143].sum()
     for k,v in zip(map143,prob[ix143]/retained):projected.append([bat,g,arm,int(k),v,retained])
     cp.append(prob[catch_ix]);cpbat.append(bat);cparm.append(arm)
   if group=='genus':
    retained=q[ix143].sum()
    for k,v in zip(map143,q[ix143]/retained):projected.append([bat,g,'oracle',int(k),v,retained])
    cp.append(q[catch_ix]);cpbat.append(bat);cparm.append('oracle')
  print(group,g,'train',len(ti),'test',len(test),flush=True)
s=pd.DataFrame(scores);s.to_csv(P/'diet_species_scores.csv',index=False)
pd.DataFrame(positive,columns=['group','held','bat','model','taxonID','observed_weight','predicted_prob','rank','seen_in_train']).to_csv(P/'held_positive_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(aud,columns=['group','held','model','train_bats','test_bats','iterations','objective','max_gradient']).to_csv(P/'optimizer_audit.csv',index=False)
(P/'diet_model_coefficients.json').write_text(json.dumps(coefficients,separators=(',',':')))
pd.DataFrame(projected,columns=['bat','held','model','taxonID','weight','retained_mass']).to_csv(P/'projected_weights143.csv.gz',index=False,compression={'method':'gzip','mtime':0})
np.savez_compressed(P/'held_genus_moth_weights.npz',taxonID=catch_keys,bat=np.array(cpbat),model=np.array(cparm),weights=np.asarray(cp))
metrics=['logloss','within_order_logloss','rank_pct','within_order_rank_pct','top20_mass','top100_mass','novel_observed_mass','novel_rank_pct','novel_within_logloss']
o=s.groupby(['group','model']).agg(n_species=('bat','nunique'),n_genera=('held','nunique'),**{v:(v,'mean') for v in metrics}).reset_index();o.to_csv(P/'diet_model_scores.csv',index=False)
gains=[]
for group in s.group.unique():
 u=s[s.group.eq(group)]
 for base,alt in [('prior','generic'),('generic','order_joint'),('order_joint','joint_full'),('generic','joint_full'),('mass_full','joint_full'),('digits_full','joint_full'),('acoustic_full','joint_full')]:
  a=u[u.model.eq(base)].set_index('bat');c=u[u.model.eq(alt)].set_index('bat');assert a.index.equals(c.index)
  for m in ['logloss','within_order_logloss','rank_pct','within_order_rank_pct','top20_mass','top100_mass','novel_rank_pct','novel_within_logloss']:
   z=a[m]-c[m] if 'logloss' in m else c[m]-a[m]
   z=z.dropna()
   gh=z.groupby(a.loc[z.index,'held']).mean()
   gains.append([group,base,alt,m,len(z),len(gh),int((z>0).sum()),float(z.mean()),float(gh.mean()),float(gh.min()) if len(gh) else None,float(gh.max()) if len(gh) else None])
pd.DataFrame(gains,columns=['group','base','added','metric','n_species','n_held_groups','positive_species','species_equal_gain','group_equal_gain','min_group_gain','max_group_gain']).to_csv(P/'diet_gains.csv',index=False)
print(o.to_string(index=False),flush=True)
