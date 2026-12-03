"""Fixed direct community FD comparison; no target-layer totals used by predictors."""
from pathlib import Path
import sys,hashlib,json,itertools
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from pyproj import Transformer
P=Path(__file__).resolve().parent; ROOT=P.parent; OUT=P/'results';OUT.mkdir(exist_ok=True)
sys.path[:0]=[str(ROOT/'fd2'),str(ROOT)]
import run as base
from vertical_fd import fd

def fnv(b):
 h=2166136261
 for k in b:h=((h^k)*16777619)&0xffffffff
 return h
assert fnv((P/'forest_coordinates.csv').read_bytes())==0x48125364
assert fnv((ROOT/'fd4/b4_rows.tsv').read_bytes())==0xbd0e0c24
traits,ranges,env,tree,dev=base.load_inputs(Path('/mnt/data'))
rows=pd.read_csv(ROOT/'fd4/b4_rows.tsv',sep='\t');rows['n']=rows.low+rows.high
assert len(rows)==72 and rows.n.sum()==3822 and not rows.duplicated(['forest','condition','species']).any()
assert rows.species.isin(traits.index).all() and rows.species.isin(tree['names']).all()
co=pd.read_csv(P/'forest_coordinates.csv').set_index('forest');c=pd.read_csv(ROOT/'fd3/results/cells.csv').set_index('cell');A=np.load(ROOT/'fd2/results/relative_profiles_and_fd.npz');names=list(A['species']);assert len(names)==245
# independently rederive fixed q from B3 for field and all mapped taxa; verify exact FD2 replay
allnames=sorted(set(names)|set(rows.species));q,*_=base.fit(dev,traits,tree,'P3','reference',allnames);q=pd.DataFrame(q,index=allnames)
qerr=float(np.max(np.abs(q.loc[names].to_numpy()-A['q'][2])));assert qerr<1e-10
Z=np.log(traits[base.COLS]);Z=(Z-Z.mean())/Z.std(ddof=0)
raw=np.unpackbits(ranges['packed'],axis=1,count=int(np.prod(ranges['shape'])),bitorder='big').astype(bool);assert raw.sum()==170745
ridx=[list(ranges['names']).index(s) for s in names];m=raw[ridx];aff=ranges['transform'];ea=env['transform'];tf=Transformer.from_crs(4326,6933,always_xy=True);geo={};audit=0;err=0.
for f in sorted(rows.forest.unique()):
 if f not in co.index:geo[f]={'status':'NO_COORDINATE'};continue
 lon,lat=co.loc[f,['lon','lat']];x,y=tf.transform(lon,lat);rr=int(np.floor((y-aff[5])/aff[4]));cc=int(np.floor((x-aff[2])/aff[0]));cell=rr*int(ranges['shape'][1])+cc
 if cell not in c.index:geo[f]={'status':'NO_COARSE_SUPPORT','cell':cell};continue
 nr=int(np.floor((y-ea[5])/ea[4]));nc=int(np.floor((x-ea[2])/ea[0]));nn=int(np.sum((env['row']==nr)&(env['col']==nc)));ss=np.array(names)[m[:,cell]];assert len(ss)==c.loc[cell,'n_species']
 geo[f]=dict(status='COARSE_SUPPORT',cell=cell,lat=lat,lon=lon,native_point_supported=nn==1,region=c.loc[cell,'region'],logH=np.log(c.loc[cell,'H_mean_m']),logBins=np.log(c.loc[cell,'effective_bins']),map_names=ss.tolist())

def metrics(ns, p):
 global audit,err
 z=Z.loc[ns].to_numpy();d=cdist(z,z);a=np.ones(len(ns));v=fd(np.column_stack([1-p,p]),a,d,z)
 # direct double sum of Rao within and gamma independent of fd() matrix formula
 joint=np.column_stack([1-p,p])/len(ns);w=joint.sum(0);gamma=d.mean();alpha=sum(np.sum(joint[:,k,None]*joint[None,:,k]*d)/w[k] for k in range(2) if w[k]>0)
 er=max(abs(v['gamma']-gamma),abs(v['beta_fraction']-(gamma-alpha)/gamma));err=max(err,er);audit+=2
 return v['gamma'],v['beta_fraction']

def fixed_features(ns):
 pp=q.loc[ns].iloc[:,8:].sum(axis=1).to_numpy();g,b=metrics(ns,pp);return dict(logN=np.log(len(ns)),gamma=g,fixedP3=b)

panels=[];supports=[];obs_source=pd.read_csv(ROOT/'fd4/results/panel_scores.csv')
for setting,mincount,minspecies in [('primary',5,3),('count10',10,3),('species5',5,5)]:
 for (f,condition),g in rows[rows.n>=mincount].groupby(['forest','condition']):
  if len(g)<minspecies or min(g.low.sum(),g.high.sum())==0:continue
  ns=g.species.tolist();obs=(g.high/g.n).to_numpy();_,y=metrics(ns,obs);o=fixed_features(ns)
  supports.append(dict(setting=setting,forest=f,condition=condition,n=len(g),captures=int(g.n.sum()),species=';'.join(ns)))
  p=obs_source[(obs_source.setting==setting)&(obs_source.forest==f)&(obs_source.condition==condition)&(obs_source.scenario=='reference')&(obs_source.kernel=='half')&(obs_source['mode']=='uncalibrated')&(obs_source.model=='P3')];assert len(p)==1
  er=max(abs(float(p.observed_beta.iloc[0])-y),abs(float(p.predicted_beta.iloc[0])-o['fixedP3']));err=max(err,er);audit+=2;assert er<1e-10
  p0=obs_source[(obs_source.setting==setting)&(obs_source.forest==f)&(obs_source.condition==condition)&(obs_source.scenario=='reference')&(obs_source.kernel=='half')&(obs_source['mode']=='conditional')&(obs_source.model=='P3')];assert len(p0)==1
  info=geo[f];record=dict(setting=setting,forest=f,condition=condition,y=y,n=len(ns),captures=int(g.n.sum()),conditionalP3=float(p0.predicted_beta.iloc[0]),**{k:v for k,v in info.items() if k!='map_names'})
  panels.append(dict(**record,roster='O',**o,field_in_map=np.nan,map_count=np.nan))
  if info['status']=='COARSE_SUPPORT':
   ms=info['map_names'];mf=fixed_features(ms);assert len(ms)>=5;assert abs(mf['gamma']-c.loc[info['cell'],'P3three_rel_gamma'])<1e-10
   panels.append(dict(**record,roster='M',**mf,field_in_map=len(set(ns)&set(ms)),map_count=len(ms)))
PANEL=pd.DataFrame(panels);PANEL.to_csv(OUT/'panel_features.csv',index=False);pd.DataFrame(supports).to_csv(OUT/'support.csv',index=False)
# Equal panel weights within forest, then equal forest weights for prediction and assessment.
F=PANEL.groupby(['setting','roster','forest'],as_index=False).agg({k:'mean' for k in ['y','logN','gamma','fixedP3','conditionalP3','logH','logBins','field_in_map','map_count','n','cell','native_point_supported']} | {'status':'first','region':'first','captures':'sum','condition':'count'})
F.rename(columns={'condition':'panels'},inplace=True);F.to_csv(OUT/'forest_features.csv',index=False)
assert F.query("setting=='primary' and roster=='O'").shape[0]==10 and F.query("setting=='primary' and roster=='M'").shape[0]==9
features={'D0':[],'D1':['logN','gamma'],'D2':['logN','gamma','logH','logBins'],'D3':['logN','gamma','fixedP3']}

def predict(train,test,model,lam):
 global audit,err
 if model=='P0':return np.zeros(len(test))
 if model=='P3':return test.fixedP3.to_numpy()
 if model=='P3_conditional':return test.conditionalP3.to_numpy()
 y=train.y.to_numpy();cs=features[model]
 if not cs:return np.full(len(test),y.mean())
 x=train[cs].to_numpy();xt=test[cs].to_numpy();mu=x.mean(0);sd=x.std(0);sd=np.where(sd>1e-12,sd,1.);x=(x-mu)/sd;xt=(xt-mu)/sd;yc=y-y.mean();n=len(y)
 beta=np.linalg.solve(x.T@x/n+lam*np.eye(len(cs)),x.T@yc/n);p=y.mean()+xt@beta
 # Independent equivalent augmented least-squares calculation
 aa=np.vstack([np.column_stack([np.ones(n),x]),np.column_stack([np.zeros(len(cs)),np.sqrt(n*lam)*np.eye(len(cs))])]);yy=np.r_[y,np.zeros(len(cs))];b2=np.linalg.lstsq(aa,yy,rcond=None)[0];p2=b2[0]+xt@b2[1:];ee=float(np.max(abs(p-p2)));err=max(err,ee);audit+=len(test);assert ee<1e-10
 return p

preds=[];pairs=[];sumrows=[];gains=[]
for setting in ['primary','count10','species5']:
 for roster,cohort in [('O','all'),('O','matched'),('M','matched')]:
  a=F[(F.setting==setting)&(F.roster==roster)].copy().sort_values('forest').reset_index(drop=True)
  if cohort=='matched':a=a[a.status=='COARSE_SUPPORT'].reset_index(drop=True)
  if len(a)<4:continue
  models=['P0','P3','D0','D1','D3']+(['D2'] if cohort=='matched' else [])+(['P3_conditional'] if roster=='O' else [])
  for lam in [.1,1.,10.]:
   for model in models:
    if model in ['P0','P3','D0','P3_conditional'] and lam!=1:continue
    for i in range(len(a)):
     train=a.drop(index=i);test=a.iloc[[i]];assert test.forest.iloc[0] not in set(train.forest)
     rawp=float(predict(train,test,model,lam)[0]);pr=float(np.clip(rawp,0,1));y=float(test.y.iloc[0]);preds.append(dict(setting=setting,roster=roster,cohort=cohort,lam=lam,model=model,forest=test.forest.iloc[0],ntrain=len(train),observed=y,predicted=pr,raw=rawp,ae=abs(pr-y),se=(pr-y)**2))
    for i,j in itertools.combinations(range(len(a)),2):
     train=a.drop(index=[i,j]);test=a.iloc[[i,j]];assert set(test.forest).isdisjoint(train.forest);dy=np.diff(test.y.to_numpy())[0]
     if abs(dy)<=1e-12:continue
     p=np.clip(predict(train,test,model,lam),0,1);dp=float(p[1]-p[0]);s=.5 if abs(dp)<=1e-12 else float(np.sign(dp)==np.sign(dy));pairs.append(dict(setting=setting,roster=roster,cohort=cohort,lam=lam,model=model,forest1=test.forest.iloc[0],forest2=test.forest.iloc[1],observed_diff=dy,predicted_diff=dp,score=s,ntrain=len(train)))
R=pd.DataFrame(preds);L=pd.DataFrame(pairs);R.to_csv(OUT/'lofo_predictions.csv',index=False);L.to_csv(OUT/'l2o_pairs.csv',index=False)
keys=['setting','roster','cohort','lam','model']
for key,g in R.groupby(keys):
 sel=np.logical_and.reduce([L[k]==v for k,v in zip(keys,key)]);l=L[sel];rho=None if g.predicted.nunique()<2 else float(spearmanr(g.observed,g.predicted).statistic)
 sumrows.append(dict(zip(keys,key),forests=len(g),MAE=g.ae.mean(),RMSE=np.sqrt(g.se.mean()),rho=rho,pair_concordance=l.score.mean(),pairs=len(l),clipped=int((g.raw!=g.predicted).sum())))
S=pd.DataFrame(sumrows);S.to_csv(OUT/'summary.csv',index=False)
for (setting,roster,cohort),gg in R.groupby(['setting','roster','cohort']):
 for lam in [.1,1.,10.]:
  g=gg[(gg.lam==lam)|((gg.lam==1)&gg.model.isin(['P0','P3','D0','P3_conditional']))];pp=g.pivot(index='forest',columns='model',values='ae')
  for b,a in [('D0','D1'),('D1','D2'),('D0','D2'),('D1','D3'),('P3','D2'),('P3','D1')]:
   if b not in pp or a not in pp:continue
   d=pp[b]-pp[a];gains.append(dict(setting=setting,roster=roster,cohort=cohort,lam=lam,baseline=b,model=a,mean_gain=d.mean(),positive=int((d>1e-12).sum()),forests=len(d),min_omit_gain=float(min((d.sum()-d)/(len(d)-1)))))
G=pd.DataFrame(gains);G.to_csv(OUT/'gains.csv',index=False)
assert err<1e-10
print('PRIMARY\n',S.query("setting=='primary' and lam==1").to_string(index=False));print('\nPRIMARY GAINS\n',G.query("setting=='primary' and lam==1").to_string(index=False));print('\nM COVERAGE\n',PANEL.query("setting=='primary' and roster=='M'")[['forest','condition','n','field_in_map','map_count','native_point_supported']].to_string(index=False));print('\nSENSITIVITY\n',G.query("roster=='M' and baseline=='D1' and model=='D2'").to_string(index=False))
pr=F.query("setting=='primary' and roster=='M'");mP=PANEL.query("setting=='primary' and roster=='M'");nreg=int(pr.region.nunique());gs=G.query("setting=='primary' and roster=='M' and baseline=='D1' and model=='D2'");ss=S.query("setting=='primary' and roster=='M' and lam==1").set_index('model');gp=gs[gs.lam==1].iloc[0];gate=bool(len(pr)>=8 and nreg>=2 and ss.loc['D2','MAE']<min(ss.loc['D0','MAE'],ss.loc['D1','MAE']) and ss.loc['D2','pair_concordance']>=.6 and ss.loc['D2','pair_concordance']-ss.loc['D1','pair_concordance']>=.05 and gp.positive/gp.forests>=.75 and gp.min_omit_gain>0 and (gs.mean_gain>0).all())
receipt=dict(status='DIRECT_FORECAST_DIAGNOSTIC_NO_GLOBAL_PROJECTION' if not gate else 'PILOT_GATE_PASSED',gate=gate,primary_forests_O=10,primary_forests_M=len(pr),regions_M=nreg,primary_field_species_panel_in_map=int(mP.field_in_map.sum()),primary_field_species_panel_total=int(mP.n.sum()),native_point_supported_forests=int(pr.native_point_supported.sum()),checks=audit,max_error=err,FD2_q_replay=qerr,models=features,penalties=[.1,1.,10.],limits=['Archived field data reused; geographic test is coarse context, not verified plot-level paired vegetation.','O observed total detected species roster, M range map species roster; M outcomes measure only the captured subset.','Two sampling strata not true calibrated lower/upper halves; no actual altitude, occupancy or abundance inference.','No target upper fraction in direct features; conditional P3 shown only as diagnostic.','Regional support insufficient; no direct worldwide map produced.'])
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt)
