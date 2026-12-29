from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import expit
P=Path(__file__).resolve().parent.parent/'forest31_3dsdm_v1'/'outputs'
M=pd.read_csv(P/'matched_bat_membership.csv.gz')
C=pd.read_csv(P/'held_forest_vertical_calibration.csv.gz')
rng=np.random.default_rng(22129)
def calc(q,B=2000):
 q=q.reset_index(drop=True);forests=np.array(sorted(q.forest.unique()));g=np.searchsorted(forests,q.forest);F=len(forests)
 u=q.groupby('forest').uniform_resource.first().reindex(forests).to_numpy()
 assert np.allclose(q.uniform_resource,u[g])
 # exact same original fit; permute forest-level field, refit all folds for every draw
 p=np.vstack([np.arange(F),[rng.permutation(F) for _ in range(B)]])
 rr=u[p[:,g]];y=q.upper_share.to_numpy();cols=['climate_score','rh99','upper_pavd_share','ln_mass']+(['rel_d3','rel_d5','ln_peak'] if q.cohort.iloc[0]=='joint' else [])
 features=q[cols].to_numpy();loss=np.zeros(B+1);base_loss=0.
 bpred=q[['forest','bat_key']].merge(C[(C['mode']==q['mode'].iloc[0])&(C.panel==q.panel.iloc[0])&(C.cohort==q.cohort.iloc[0])&C.model.eq('base')][['forest','bat_key','predicted_upper']],on=['forest','bat_key'],validate='one_to_one').predicted_upper.to_numpy()
 LL=lambda yy,eta:np.logaddexp(0,eta)-yy*eta
 for k in range(F):
  tr=g!=k;te=~tr;n=tr.sum();N=B+1
  w=(1/np.bincount(g)[g[tr]]);w=w/w.mean()
  x=features[tr];mu=x.mean(axis=0);sd=np.maximum(x.std(axis=0),1e-7);x=(x-mu)/sd;xte=(features[te]-mu)/sd
  r=rr[:,tr];rmu=r.mean(axis=1);rsd=np.maximum(r.std(axis=1),1e-7);r=(r-rmu[:,None])/rsd[:,None];rt=(rr[:,te]-rmu[:,None])/rsd[:,None]
  # batched ridge Newton
  X=np.concatenate([np.broadcast_to(np.column_stack([np.ones(n),x]),(N,n,len(cols)+1)),r[:,:,None]],axis=2)
  Z=np.concatenate([np.broadcast_to(np.column_stack([np.ones(te.sum()),xte]),(N,te.sum(),len(cols)+1)),rt[:,:,None]],axis=2)
  pp=X.shape[2];penalty=np.diag([0]+[4]*(pp-1));beta=np.zeros((N,pp))
  for _ in range(15):
   eta=np.einsum('nmp,np->nm',X,beta);p0=expit(eta)
   gr=np.einsum('nmp,nm->np',X,w*(p0-y[tr]))+beta@penalty
   H=np.einsum('nmi,nmj,nm->nij',X,X,w*p0*(1-p0))+penalty
   step=np.linalg.solve(H,gr[:,:,None])[:,:,0];beta-=step
   if np.max(np.abs(step))<1e-7:break
  eta=np.einsum('nmp,np->nm',Z,beta);loss+=LL(y[te],eta).mean(axis=1)/F
  pr=np.clip(bpred[te],1e-8,1-1e-8);base_loss+=(-y[te]*np.log(pr)-(1-y[te])*np.log1p(-pr)).mean()/F
 return base_loss,loss
rows=[]
for (mode,panel,cohort),q in M.groupby(['mode','panel','cohort']):
 if panel not in ['presence_union_15km','presence_union_5km']:continue
 base,loss=calc(q,1999);res=pd.read_csv(P/'calibration_scores.csv').query("mode==@mode and panel==@panel and cohort==@cohort and model=='uniform_resource'").forest_equal_logloss.iloc[0]
 assert abs(loss[0]-res)<2e-5,(loss[0],res)
 print(mode,panel,cohort,'F',q.forest.nunique(),'gain',base-loss[0],'permutation p (improvement)',(1+(loss[1:]<=loss[0]).sum())/len(loss),flush=True)

 rows.append(dict(mode=mode,panel=panel,cohort=cohort,forests=q.forest.nunique(),observed_gain=base-loss[0],p=(1+(loss[1:]<=loss[0]).sum())/len(loss),n_permutations=len(loss)-1))
T=pd.DataFrame(rows);T['p_holm_within_panel']=np.nan
for panel,z in T.groupby('panel'):
 order=z.p.sort_values().index;v=T.loc[order,'p'].to_numpy();T.loc[order,'p_holm_within_panel']=np.minimum(1,np.maximum.accumulate(v*np.arange(len(v),0,-1)))
T.to_csv(Path(__file__).resolve().parent/'outputs/refit_resource_permutation.csv',index=False)
