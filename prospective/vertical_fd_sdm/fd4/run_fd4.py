"""FD4: fixed-profile transport to archived external capture panels. Conditional diagnostic, not calibrated SDM."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd
from scipy.special import expit,logit
from scipy.optimize import brentq
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent; ROOT=P.parent
sys.path[:0]=[str(ROOT/'fd2'),str(ROOT)]
import run as old
from vertical_fd import fd
out=P/'results';out.mkdir(exist_ok=True)
b=(P/'b4_rows.tsv').read_bytes();h=2166136261
for k in b:h=((h^k)*16777619)&0xffffffff
assert h==0xbd0e0c24
rows=pd.read_csv(P/'b4_rows.tsv',sep='\t');assert len(rows)==72 and rows.low.sum()==2659 and rows.high.sum()==1163 and not rows.duplicated(['forest','condition','species']).any()
traits,ranges,env,tree,dev=old.load_inputs(Path('/mnt/data'))
train=dev.species.unique();genera={x.split('_')[0] for x in train}
rows['trait']=rows.species.isin(traits.index);rows['tree']=rows.species.isin(tree['names']);rows['novel_genus']=~rows.species.str.split('_').str[0].isin(genera);rows['n']=rows.low+rows.high
assert not set(rows.forest)&{'BDFFP','Makiling','Mocoa','PedrasGrandes'}
rows.to_csv(out/'source_support.csv',index=False)
valid=rows[rows.trait&rows.tree].copy();names=sorted(valid.species.unique());print('admitted before panel thresholds:',len(valid),len(names),valid.forest.nunique(),flush=True)
X=np.log(traits[old.COLS].to_numpy());zz=pd.DataFrame((X-X.mean(0))/X.std(0),index=traits.index,columns=old.COLS);q={};fit_replay={}
for scenario in old.SCENARIOS:
 for model in ['P0','P2','P3']:
  profiles,val,grad,parameters=old.fit(dev,traits,tree,model,scenario,names);q[scenario,model]=pd.DataFrame(profiles,index=names);fit_replay[scenario,model]=grad
# Exact fixed half-height mass, or hypothetical ordered interval kernels from training geometry.
ops={'half':np.stack([np.r_[np.ones(8),np.zeros(8)],np.r_[np.zeros(8),np.ones(8)]])}
for site,(H,_,_,lo,hi,el,eh) in old.SITE.items():
 edges=np.linspace(0,H,17)
 def kern(r):return np.maximum(0,np.minimum(edges[1:],r[1])-np.maximum(edges[:-1],r[0]))/(H/16)/(r[1]-r[0])
 ops[site]=np.stack([kern(lo),kern(hi)])
# Geometry only; no imported effort ratio from different study.
results=[];preds=[];checks=0;maxerr=0;support=[]
settings=[('primary',5,3,False),('count10',10,3,False),('species5',5,5,False),('novel_genus',5,3,True)]
for setting,mincount,minspecies,novel in settings:
 rr=valid[(valid.n>=mincount)&((not novel)|valid.novel_genus)].copy(); admitted=[]
 for (forest,condition),g in rr.groupby(['forest','condition']):
  if len(g)<minspecies or min(g.low.sum(),g.high.sum())==0:continue
  admitted.append(g);ns=g.species.tolist();z=zz.loc[ns].to_numpy();d=cdist(z,z);pobs=(g.high/g.n).to_numpy();obs=fd(np.c_[1-pobs,pobs],np.ones(len(g)),d,z);mu=pobs.mean();oC=obs['cwm'][1]-obs['cwm'][0];oQ=obs['within'];
  for scenario in old.SCENARIOS:
   for kernel,op in ops.items():
    for model in ['P0','P2','P3']:
     Q=q[scenario,model].loc[ns].to_numpy();m=Q@op.T;lp=np.log(m[:,1])-np.log(m[:,0]);
     for mode in ['conditional','uncalibrated']:
      if mode=='conditional':
       intercept=brentq(lambda b:expit(b+lp).mean()-mu,-100,100,xtol=1e-13);pp=expit(intercept+lp);err=abs(pp.mean()-mu);maxerr=max(maxerr,err);checks+=1
      else:intercept=0.;pp=expit(lp)
      r=fd(np.c_[1-pp,pp],np.ones(len(g)),d,z);cw=r['cwm'][1]-r['cwm'][0];
      a=np.c_[1-pp,pp]/len(g);mass=a.sum(0);direct=sum((a[:,i]@d@a[:,i])/mass[i] for i in range(2));err=abs(d.mean()-direct-r['beta']);maxerr=max(maxerr,err);checks+=1
      if model=='P0':assert r['beta']<1e-10
      results.append(dict(setting=setting,forest=forest,condition=condition,n=len(g),scenario=scenario,kernel=kernel,mode=mode,model=model,observed_beta=obs['beta_fraction'],predicted_beta=r['beta_fraction'],beta_MAE=abs(r['beta_fraction']-obs['beta_fraction']),CWM_MSE=np.mean((cw-oC)**2),Rao_MAE=np.mean(abs(r['within']-oQ)),allocation_MAE=np.mean(abs(pp-pobs)),mean_observed=mu,mean_predicted=pp.mean(),intercept=intercept))
      if setting=='primary' and scenario=='reference' and kernel=='half':
       for i,s in enumerate(ns):preds.append(dict(forest=forest,condition=condition,species=s,mode=mode,model=model,observed=pobs[i],predicted=pp[i]))
 if admitted:
  ss=pd.concat(admitted);support.append(dict(setting=setting,forests=ss.forest.nunique(),panels=ss.groupby(['forest','condition']).ngroups,rows=len(ss),taxa=ss.species.nunique(),genera=ss.species.str.split('_').str[0].nunique(),captures=int(ss.n.sum())))
 else:support.append(dict(setting=setting,forests=0,panels=0,rows=0,taxa=0,genera=0,captures=0))
assert maxerr<1e-10
R=pd.DataFrame(results);R.to_csv(out/'panel_scores.csv',index=False);pd.DataFrame(preds).to_csv(out/'primary_predictions.csv',index=False);S=pd.DataFrame(support);S.to_csv(out/'support.csv',index=False)
metrics=['beta_MAE','CWM_MSE','Rao_MAE','allocation_MAE'];keys=['setting','scenario','kernel','mode','model'];F=R.groupby(keys+['forest'])[metrics].mean().reset_index();A=F.groupby(keys)[metrics].mean().reset_index();A.to_csv(out/'summary.csv',index=False)
primary=F[(F.setting=='primary')&(F.scenario=='reference')&(F.kernel=='half')&(F['mode']=='conditional')];primary.to_csv(out/'primary_forest_scores.csv',index=False)
print(S.to_string(index=False));print('\nPRIMARY\n',A[(A.setting=='primary')&(A.scenario=='reference')&(A.kernel=='half')].to_string(index=False));
G=[]
for (setting,scenario,kernel,mode),gg in F.groupby(keys[:-1]):
 for m in metrics:
  p=gg.pivot(index='forest',columns='model',values=m)
  for base in ['P0','P2']:
   delta=p[base]-p.P3;G.append(dict(setting=setting,scenario=scenario,kernel=kernel,mode=mode,metric=m,baseline=base,mean_gain=delta.mean(),positive=int((delta>1e-12).sum()),forests=len(delta),min_omit_forest=float(min((delta.sum()-delta)/(len(delta)-1))) if len(delta)>1 else np.nan))
G=pd.DataFrame(G);G.to_csv(out/'gains.csv',index=False);g=G.query("setting=='primary' and scenario=='reference' and kernel=='half' and mode=='conditional'");print('\nGAINS\n',g.to_string(index=False));print('\nSENSITIVITY\n',G.query("setting=='primary' and mode=='conditional' and metric in ['beta_MAE','CWM_MSE']").groupby(['metric','baseline']).mean_gain.agg(['min','max']).to_string())
p=S.set_index('setting').loc['primary'];a=g[g.metric.isin(['beta_MAE','CWM_MSE'])];rob=G.query("setting=='primary' and mode=='conditional' and metric in ['beta_MAE','CWM_MSE']");c10=G.query("setting=='count10' and scenario=='reference' and kernel=='half' and mode=='conditional' and metric in ['beta_MAE','CWM_MSE']");gate=bool(p.forests>=8 and p.taxa>=20 and (a.mean_gain>0).all() and (a.positive/a.forests>=.75).all() and (a.min_omit_forest>0).all() and (rob.mean_gain>0).all() and len(c10)==4 and (c10.mean_gain>0).all());
receipt=dict(status='CONDITIONAL_CAPTURE_DIAGNOSTIC_ONLY',primary_gate=gate,source='B4_INPUT_SUBSET.json dc712efcff589ce7687fbd4a21283566abea1541',source_rows=72,source_rows_fnv32='bd0e0c24',traits_tree_matched_rows=len(valid),traits_tree_matched_taxa=len(names),support=support,audit_checks=checks,max_error=maxerr,source_limits=['B4 archived panels previously used for ordinal tests; external to B3 development, not fresh independent surveys.','Conditional intercept uses observed aggregate upper fraction.','Half-height and alternative ordered kernels hypothetical, not actual detector geometry; observed allocation is recorded captures not true height use.','Equal species weight, fixed trait space, no model retuning.','No PAVD transfer or full SDM validation possible.'])
(out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt)
