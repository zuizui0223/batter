"""MD4C2 exploratory conditional acoustic matching, original thermal ID denominator."""
import sys, zipfile, io, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
p,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
def sha(b):return hashlib.sha256(b).hexdigest()
assert sha(p.read_bytes())=='37f7aeefda54d97a7e6c12ffe8938597da109585a99b7d09e752095388347f69'
with zipfile.ZipFile(p) as z:
 assert z.testzip() is None
 def read(n,h):
  b=z.read('osf/'+n);assert sha(b)==h;return pd.read_csv(io.BytesIO(b))
 a=read('BioSounds tags.csv','542098535ef1e95cf19494b7475ed806ea6d79e7108a11a5b9ba9b4156b96b7e')
 s=read('Surveys.csv','85b1a84b8bf0d7a5882e8d7695555648395abe9d60cc3e2ee9a6d99d74bab371')
 pl=read('Plots.csv','c03b8acbdfdf60d701b1d8515ba1dad2f2de0e244564020245390f415844b0d7')
assert len(a)==919 and a.tag_id.is_unique and a.groupby('recording_id')[['Plot','Date','recording.name']].nunique().max().eq(1).all()
t=a.loc[a.thermal_ID.notna()].copy();assert len(t)==109 and not t.duplicated(['Plot','thermal_ID']).any() and t.thermal_ID.is_unique
assert t.binomial.notna().all() and t.Species.eq(t.binomial).all();t['y']=t.binomial.ne('thermal bat detection').astype(int)
assert t.y.sum()==94 and (1-t.y).sum()==15 and a.thermal_ID.isna().sum()==810 and t.number_of_individuals.eq(1).all()
assert a.loc[a.thermal_ID.isna(),'binomial'].ne('thermal bat detection').all()
assert np.isfinite(t.activity_s).all() and (t.activity_s>0).all()
s['Date']=pd.to_datetime(s.Date,format='%d/%m/%Y').dt.strftime('%Y-%m-%d');assert set(t.Plot)<=set(pl.Plot)
assert set(map(tuple,t[['Plot','Date']].drop_duplicates().values))<=set(map(tuple,s[['Plot','Date']].drop_duplicates().values))
def summary(keys):
 g=t.groupby(keys).y.agg(events='size',matches='sum').reset_index();g['rate']=g.matches/g.events
 return g
site=summary(['Plot']);night=summary(['Plot','Date']);site.to_csv(out/'site_summary.csv',index=False);night.to_csv(out/'night_summary.csv',index=False)
def fit_logduration(tr,te):
 y=tr.y.values; raw=np.log(tr.activity_s.values); mu=raw.mean(); sd=raw.std();assert sd>0
 x=(raw-mu)/sd;B=np.c_[np.ones(len(x)),x];pen=np.array([0.,.1])
 def fg(b):
  eta=B@b;return float(np.mean(np.logaddexp(0,eta)-y*eta)+.5*np.dot(pen*b,b)),B.T@(expit(eta)-y)/len(y)+pen*b
 opt=minimize(fg,np.array([0.,0.]),jac=True,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-10,'maxiter':500});assert opt.success and max(abs(opt.jac))<1e-6
 pred=expit(opt.x[0]+opt.x[1]*(np.log(te.activity_s.values)-mu)/sd)
 # independently finite-difference gradient
 delta=1e-5; gg=np.array([(fg(opt.x+np.eye(2)[j]*delta)[0]-fg(opt.x-np.eye(2)[j]*delta)[0])/(2*delta) for j in range(2)])
 assert max(abs(gg-opt.jac))<1e-8
 return pred,opt.x.tolist(),float(max(abs(gg-opt.jac)))
def loss(y,p):return -(y*np.log(p)+(1-y)*np.log1p(-p))
R={'status':'THERMAL_REFERENCE_DIAGNOSTIC_COMPLETE_GUILD_AND_HEIGHT_STOP','source_sha256':sha(p.read_bytes()),'counts':{'all_tags':len(a),'thermal':len(t),'matched':int(t.y.sum()),'thermal_only':int((1-t.y).sum()),'audio_only':int(a.thermal_ID.isna().sum()),'sites':len(site),'nights':len(night),'survey_rows':len(s)},'event_weighted':float(t.y.mean()),'site_equal':float(site.rate.mean()),'night_equal':float(night.rate.mean()),'site_rates':site.to_dict('records'),'night_rates':night.to_dict('records'),'duration_s_by_match':{str(k):{'n':len(v),'median':float(v.activity_s.median()),'mean':float(v.activity_s.mean())} for k,v in t.groupby('y')},'splits':{},'no_species_or_height_calibration':True}
allrows=[];grad=0
for key in ['Date','Plot']:
 folds=[];rows=[]
 for group in sorted(t[key].unique()):
  tr=t.loc[t[key]!=group];te=t.loc[t[key]==group]; assert len(tr)>=10 and tr.y.nunique()==2
  pooled=(tr.y.sum()+.5)/(len(tr)+1)
  g=tr.groupby(key).y.agg(['sum','size']);equal=((g['sum']+.5)/(g['size']+1)).mean()
  pdur,b,err=fit_logduration(tr,te);grad=max(grad,err)
  y=te.y.values; ll={m:loss(y,pred) for m,pred in [('pooled',pooled),('equal_group',equal),('duration',pdur)]}
  folds.append({'group':group,'n':len(te),'matches':int(y.sum()),'pooled_rate':float(pooled),'equal_group_rate':float(equal),'duration_beta_sd':b[1],**{m:float(v.mean()) for m,v in ll.items()}})
  for i,yi in enumerate(y):rows.append({'split':key,'group':group,'matched':int(yi),'pooled_p':float(pooled),'equal_group_p':float(equal),'duration_p':float(pdur[i]),**{m+'_loss':float(v[i]) for m,v in ll.items()}})
 f=pd.DataFrame(folds);v=pd.DataFrame(rows);assert len(v)==109
 R['splits'][key]={'folds':folds,'event_equal_loss':{m:float(v[m+'_loss'].mean()) for m in ll},'group_equal_loss':{m:float(f[m].mean()) for m in ll},'duration_wins_vs_pooled':int((f.duration<f.pooled).sum()),'duration_wins_vs_equal':int((f.duration<f.equal_group).sum())}
 allrows.extend(rows)
pd.DataFrame(allrows).to_csv(out/'held_predictions.csv',index=False)
R['max_gradient_replay_error']=grad;R['survey_groups_without_tag_records']=sorted([list(x) for x in set(map(tuple,s[['Plot','Date']].drop_duplicates().values))-set(map(tuple,a[['Plot','Date']].drop_duplicates().values))]);R['duration_full_fit_beta_sd']=fit_logduration(t,t)[1][1]
(out/'result.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n');print(json.dumps(R,indent=2,allow_nan=False))
