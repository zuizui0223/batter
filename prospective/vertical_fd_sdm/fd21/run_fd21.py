"""FD21: retrospective paired recorded-layer contrasts; not actual height calibration.
Protocol frozen in 8c5325899cf534954266543254b7bb9e54555972.
"""
from pathlib import Path
import hashlib,zipfile,json,sys,itertools,math
import numpy as np,pandas as pd
from scipy.special import expit,xlogy
from scipy.spatial.distance import cdist
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;I=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data');O=P/'results';O.mkdir(exist_ok=True)
PINS={'fd21-pinned-forest-input.zip':'c3148b7091311d481305d7c6dbc8b120465410926495f2d5ddba84abbda7b878','crane-physical-lsa-crosswalk.zip':'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','bat_vertical_fd_FD4.zip':'d941acc5c552215ce85014cf0db99be58fa3e4b53c64bd5f7ad214c920413fbd','bat_vertical_fd_FD20.zip':'c574c209c26308b4ad90e1248c714fbae29eb41b45c830e5b064adfc62eb0be1'}
checks=0;maxerr=0.
def ck(x):
 global checks
 assert np.all(x),x;checks+=np.asarray(x).size
def close(a,b,tol=1e-9):
 global maxerr,checks
 a=np.asarray(a);b=np.asarray(b);ck(a.shape==b.shape);err=float(np.max(abs(a-b))) if a.size else 0.;assert err<=tol,err;checks+=a.size;maxerr=max(maxerr,err)
Z={}
for n,h in PINS.items():
 p=I/n;ck(hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==h);z=zipfile.ZipFile(p);ck(z.testzip() is None);Z[n]=z
z,zt,za,z4,z20=Z.values()
b=z.read('field_match.csv');ck(hashlib.sha256(b).hexdigest()=='389494143fce36ccb1ac04952c544bcbacfea97f904aa744c38df70756d8a9d6');ck(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='1e51992869f51d50fad44c9f3e2b24d0f07f9e27')
b=z.read('B15_ACOUSTIC_INPUT.json');ck(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='12639b6219274d1756a3755546aabbea41c093de');geom=json.loads(b)
f=pd.read_csv(z.open('field_match.csv'));ck(len(f)==332);ck(not f.duplicated(['method','forest','species']).any());ck(f.effort_ratio.gt(0).all())
cap=pd.read_csv(z4.open('vertical_fd_sdm/fd4/b4_rows.tsv'),sep='\t');ck(len(cap)==72);ck(not cap.duplicated(['forest','condition','species']).any())
t=pd.read_csv(zt.open('primary_LSA_physical.csv'));t['species']=t['scientificName.iucn'].str.lower().str.replace(' ','_',regex=False);t=t.set_index('species');a=pd.read_csv(za.open('candidate_table.csv'));a['species']=a.Species.str.strip().str.lower().str.replace(r'\s+','_',regex=True);a=a.set_index('species');ck(len(t)==280 and len(a)==329 and t.index.is_unique and a.index.is_unique)
colsF=['AR','WL_N_m2','mass_g_physical'];colsA=['PF','Band','Call  Dur'];X=np.log(t[colsF]);Y=np.log(a[colsA]);ck(np.isfinite(X).all().all() and np.isfinite(Y).all().all());X=(X-X.mean())/X.std(ddof=0);Y=(Y-Y.mean())/Y.std(ddof=0);names=sorted(set(X.index)&set(Y.index));ck(len(names)==164);X=X.loc[names].to_numpy();Y=Y.loc[names].to_numpy();genus=np.array([s.split('_')[0] for s in names]);G=np.unique(genus);B=(genus[:,None]==G[None,:]).astype(float);idx={s:i for i,s in enumerate(names)}
models={'D0':np.empty((len(names),0)),'F':X,'A':Y,'FA':np.c_[X,Y],'B':B,'BF':np.c_[B,X],'BFA':np.c_[B,X,Y]}
EX={'BDFFP','Makiling','Mocoa'}
region={'Aargau':'Europe','Bavarian':'Europe','Thayatal':'Europe','Apennines':'Europe','Belarus_E1':'Europe','Greensboro':'North_America','Palanan':'Asia','Dzibilchaltun':'North_America','Makiling':'Asia'}
def source(d,source):
 d=d.copy();d['source']=source
 if 'condition' not in d:d['condition']='pooled'
 d['total']=d.low+d.high
 ck((d[['low','high']].to_numpy()>=0).all());ck((d[['low','high']].to_numpy()==d[['low','high']].to_numpy().astype(int)).all())
 d['matched']=d.species.isin(names);d['development']=d.forest.isin(EX);d['region']=d.forest.map(region).fillna('South_America');d['genus']=d.species.str.split('_').str[0];return d
sources={'acoustic':source(f[f.method=='acoustic'],'M1_acoustic'),'capture':source(cap,'FD4_capture'),'capture_M1':source(f[f.method=='capture'],'M1_capture')}
ck(sum(int(sources[k].matched.sum()) for k in ['acoustic','capture_M1'])==116)
# Invariant source effort within panel, where available. It cancels in paired log odds.
for k,d in sources.items():
 if 'effort_ratio' in d:ck((d.groupby(['forest','condition']).effort_ratio.nunique()==1).all())
def eligible(d,cut=5,minn=3):
 d=d[d.matched&~d.development&(d.total>=cut)].copy()
 good=[]
 for _,g in d.groupby(['forest','condition'],sort=True):
  if len(g)>=minn and min(g.low.sum(),g.high.sum())>0:good.append(g)
 return pd.concat(good,ignore_index=True) if good else d.iloc[:0].copy()
# support/attrition recorded independently of scores
support=[];dsets={}
for k,d in sources.items():
 for cut,minn in [(5,3),(10,3),(5,4)]:
  dd=eligible(d,cut,minn);dsets[(k,cut,minn)]=dd
  for (forest,cond),g in d.groupby(['forest','condition']):
   gg=dd[(dd.forest==forest)&(dd.condition==cond)];support.append(dict(source=k,cut=cut,min_species=minn,forest=forest,condition=cond,region=g.region.iloc[0],source_rows=len(g),matched_rows=int(g.matched.sum()),eligible_before_panel=int((g.matched&~g.development&(g.total>=cut)).sum()),admitted=len(gg),low=int(gg.low.sum()),high=int(gg.high.sum()),development=bool(g.development.iloc[0])))
pd.DataFrame(support).to_csv(O/'support.csv',index=False)
# Exact source overlap (not independently pooled)
left=sources['capture'][['forest','condition','species','low','high']];right=sources['capture_M1'][['forest','condition','species','low','high']];overlap=left.merge(right,on=['forest','condition','species'],suffixes=('_b4','_m1'));overlap['equal_counts']=(overlap.low_b4==overlap.low_m1)&(overlap.high_b4==overlap.high_m1);overlap.to_csv(O/'capture_source_overlap.csv',index=False)
# Pair generation with equal forest, panel, pair weights
pairs_cache={}
def pairdata(d,offset=None):
 rows=[]
 for (forest,cond),g in d.groupby(['forest','condition'],sort=True):
  rr=list(g.sort_values('species').itertuples());n=len(rr);pc=n*(n-1)//2;ck(pc>0)
  for x,y in itertools.combinations(rr,2):
   i,j=idx[x.species],idx[y.species];yi=math.log((x.high+.5)/(x.low+.5));yj=math.log((y.high+.5)/(y.low+.5));off=0. if offset is None else offset[(forest,x.species)]-offset[(forest,y.species)]
   rows.append(dict(forest=forest,condition=cond,s1=x.species,s2=y.species,i=i,j=j,y=yi-yj,offset=off,low1=int(x.low),high1=int(x.high),low2=int(y.low),high2=int(y.high),pair_count=pc))
 p=pd.DataFrame(rows)
 if len(p):
  nfor=p.forest.nunique();npa=p[['forest','condition']].drop_duplicates().groupby('forest').size();p['w']=1/(nfor*p.forest.map(npa)*p.pair_count);close(p.w.sum(),1.);close(p.groupby('forest').w.sum().to_numpy(),np.repeat(1/nfor,nfor));ck(not p.duplicated(['forest','condition','s1','s2']).any())
 return p

def fit(p,model,lam):
 F=models[model];A=F[p.i.to_numpy()]-F[p.j.to_numpy()];v=p.y.to_numpy()-p.offset.to_numpy();w=p.w.to_numpy();
 if A.shape[1]==0:return np.empty(0)
 # solve normal equations and independent augmented least-squares, with same objective
 Aw=A*np.sqrt(w[:,None]);bw=v*np.sqrt(w);coef=np.linalg.solve(Aw.T@Aw+lam*np.eye(A.shape[1]),Aw.T@bw);ref=np.linalg.lstsq(np.vstack([Aw,np.sqrt(lam)*np.eye(A.shape[1])]),np.r_[bw,np.zeros(A.shape[1])],rcond=None)[0];close(coef,ref,1e-9);close(Aw.T@(Aw@coef-bw)+lam*coef,np.zeros(len(coef)),1e-9);ck(np.isfinite(coef).all());return coef

def conditional_ce(r,delta):
 n1=r.low1+r.high1;n2=r.low2+r.high2;ht=r.high1+r.high2;N=n1+n2
 if ht==0 or ht==N:return 0.,1
 # Exact continuous expected margins using a common logit offset. No true conditional count-likelihood claim.
 b=brentq(lambda v:n1*expit(v+delta/2)+n2*expit(v-delta/2)-ht,-abs(delta)-80,abs(delta)+80,xtol=1e-13);u=expit(b+delta/2);v=expit(b-delta/2);close(n1*u+n2*v,ht,1e-7)
 loss=(n1*np.logaddexp(0,b+delta/2)-r.high1*(b+delta/2)+n2*np.logaddexp(0,b-delta/2)-r.high2*(b-delta/2))/N
 # direct table expected-cell check on finite values
 if 0<u<1 and 0<v<1:close(math.log(u/(1-u))-math.log(v/(1-v)),delta,1e-7)
 return float(loss),0

def beta_ratio(q,D):
 q=np.asarray(q);n=len(q);p=np.full(n,1/n);w=q.mean();g=p@D@p
 if g<=1e-14:return np.nan
 if w<=0 or w>=1:return 0.
 u=p*q/w;l=p*(1-q)/(1-w);beta=g-w*(u@D@u)-(1-w)*(l@D@l);direct=w*(1-w)*(2*u@D@l-u@D@u-l@D@l);close(beta,direct);ck(beta>=-1e-10);return float(max(0.,beta)/g)

predrows=[];foldrows=[];betarows=[];stops=[];coefrows=[]
def run_cv(key,d,cut,minn,lam,split='forest',other=None,offset=None,setting=None):
 label=setting or f'{split}_c{cut}_n{minn}_l{lam:g}'
 for forest,te0 in d.groupby('forest',sort=True):
  tr=(d if other is None else other);tr=tr[tr.forest!=forest].copy();te=te0.copy()
  if split=='cold_genus':tr=tr[~tr.genus.isin(te.genus)]
  if other is not None:te=te[te.species.isin(tr.species)]
  tr=eligible(tr,cut,minn);te=eligible(te,cut,minn)
  if tr.forest.nunique()<3 or tr.species.nunique()<8 or not len(te):
   stops.append(dict(source=key,setting=label,forest=forest,donor_forests=tr.forest.nunique(),donor_taxa=tr.species.nunique(),held_rows=len(te),reason='support'));continue
  ck(not (tr.forest==forest).any())
  if split=='cold_genus':ck(not set(tr.genus)&set(te.genus))
  ptr=pairdata(tr,offset);pte=pairdata(te,offset);assert len(ptr) and len(pte)
  for model in models:
   co=fit(ptr,model,lam);F=models[model];D=F[pte.i.to_numpy()]-F[pte.j.to_numpy()];pr=D@co+pte.offset.to_numpy();
   coefrows.append(dict(source=key,setting=label,forest=forest,model=model,donor_forests=tr.forest.nunique(),donor_taxa=tr.species.nunique(),coefficients=json.dumps(co.tolist())))
   for r,v in zip(pte.itertuples(),pr):
    ce,deg=conditional_ce(r,float(v));sgn=np.nan if abs(r.y)<=1e-12 else float(.5 if abs(v)<=1e-12 else np.sign(v)==np.sign(r.y));predrows.append(dict(source=key,setting=label,model=model,forest=forest,condition=r.condition,s1=r.s1,s2=r.s2,observed=r.y,predicted=float(v),squared_error=(r.y-v)**2,ce=ce,degenerate=deg,concordance=sgn))
   for cond,g in te.groupby('condition',sort=True):
    ids=[idx[s] for s in g.species];eta=F[ids]@co+(0 if offset is None else np.array([offset[(forest,s)] for s in g.species]));obs=(g.high.to_numpy()+.5)/(g.total.to_numpy()+1);m=obs.mean();b=brentq(lambda b:expit(eta+b).mean()-m,-max(abs(eta),default=0)-80,max(abs(eta),default=0)+80);p=expit(eta+b);close(p.mean(),m)
    for domain,Z0 in [('F',X),('A',Y)]:
     dist=cdist(Z0[ids],Z0[ids]);o=beta_ratio(obs,dist);v=beta_ratio(p,dist);betarows.append(dict(source=key,setting=label,model=model,forest=forest,condition=cond,domain=domain,observed=o,predicted=v,abs_error=abs(o-v)))
for k in sources:
 for cut,minn,lam in [(5,3,.1),(5,3,.03),(5,3,.3),(5,3,1.),(10,3,.1),(5,4,.1)]:run_cv(k,dsets[(k,cut,minn)],cut,minn,lam)
 run_cv(k,dsets[(k,5,3)],5,3,.1,split='cold_genus')
# strict cross-method transfer support, no additional shared-genus rescue
for k,donor in [('acoustic','capture'),('capture','acoustic')]:run_cv(k,dsets[(k,5,3)],5,3,.1,split='cross_method',other=dsets[(donor,5,3)])
# FD20 nominal geometric offset admission: source exact counts and all positive expected masses
geometry=[];glookup={(p['f'],p['s']):p for p in geom['panels']};ck(len(glookup)==len(geom['panels']));offsets={s:{} for s in ['loss40','loss30','loss50','constant30','upper_loss10']};gf=np.array([10,20,30,40,50]);sl=np.array([9.34,12.15,13.96,16.27,18.58]);
for r in sources['acoustic'].itertuples():
 if not r.matched or r.development or r.total<5:continue
 p=glookup.get((r.forest,r.species));pf=float(a.loc[r.species,'PF']);exact=bool(p is not None and p['n'][0]==r.low and p['n'][-1]==r.high);ok=exact and 10<=pf<=50;reason='exact_frequency_geometry' if ok else 'geometry_or_counts' if not exact else 'frequency_outside'
 if ok:
  h=p['H']*(np.arange(16)+.5)/16
  for setting in offsets:
   L=30 if setting=='loss30' else 50 if setting=='loss50' else 40;freq=30 if setting=='constant30' else pf;R0=np.exp((L-.58)/np.interp(freq,gf,sl));R1=np.exp((L-.58-(10 if setting=='upper_loss10' else 0))/np.interp(freq,gf,sl));v=[]
   for det,R in [(p['z'][0],R0),(p['z'][-1],R1)]:
    # uniform q, average nominal detector positions, identical exposure
    area=np.pi*np.maximum(0,R**2-(h[:,None]-np.asarray(det)[None,:])**2).mean();direct=sum(math.pi*max(0.,R*R-(x-y)**2) for x in h for y in det)/(16*len(det));close(area,direct,1e-7);v.append(area)
   if min(v)<=0:ok=False;reason='zero_layer_expected_support'
   else:offsets[setting][(r.forest,r.species)]=float(np.log(v[1]/v[0]))
 geometry.append(dict(forest=r.forest,species=r.species,PF=pf,exact_counts_geometry=exact,all_scenarios_positive=ok,reason=reason))
geo=pd.DataFrame(geometry);geo.to_csv(O/'geometry_support.csv',index=False);good=set(map(tuple,geo.loc[geo.all_scenarios_positive,['forest','species']].to_numpy()));d=sources['acoustic'].copy();d=d[[ (r.forest,r.species) in good for r in d.itertuples() ]];d=eligible(d)
geom_result={'admitted_forests':int(d.forest.nunique()),'admitted_rows':len(d),'forest_counts':d.groupby('forest').size().to_dict(),'decision':'SUPPORT_STOP' if d.forest.nunique()<4 else 'RUN_SCENARIOS'}
if d.forest.nunique()>=4:
 for setting,off in offsets.items():run_cv('acoustic_geometry',d,5,3,.1,offset=off,setting=setting)
 run_cv('acoustic_geometry',d,5,3,.1,setting='no_offset')
# write predictions, independently aggregate equal panels then forests; equal support for model comparisons
PRED=pd.DataFrame(predrows);BETA=pd.DataFrame(betarows);PRED.to_csv(O/'pair_predictions.csv',index=False);BETA.to_csv(O/'beta_predictions.csv',index=False);pd.DataFrame(stops).to_csv(O/'stops.csv',index=False);pd.DataFrame(coefrows).to_csv(O/'coefficients.csv',index=False)
K=['source','setting','model','forest'];fm=PRED.groupby(K+['condition'],as_index=False).agg(mse=('squared_error','mean'),ce=('ce','mean'),concordance=('concordance','mean'),pairs=('s1','size'),degenerate=('degenerate','sum')).groupby(K,as_index=False).agg(mse=('mse','mean'),ce=('ce','mean'),concordance=('concordance','mean'),pairs=('pairs','sum'),degenerate=('degenerate','sum'))
bb=BETA.groupby(K+['domain'],as_index=False).abs_error.mean().pivot(index=K,columns='domain',values='abs_error').reset_index().rename(columns={'F':'F_beta_mae','A':'A_beta_mae'});fm=fm.merge(bb,on=K,validate='one_to_one');fm.to_csv(O/'forest_scores.csv',index=False)
sm=fm.groupby(K[:-1],as_index=False).agg(forests=('forest','size'),mse=('mse','mean'),ce=('ce','mean'),concordance=('concordance','mean'),F_beta_mae=('F_beta_mae','mean'),A_beta_mae=('A_beta_mae','mean'),pairs=('pairs','sum'),degenerate=('degenerate','sum'));sm.to_csv(O/'summary.csv',index=False)
gains=[]
for (k,s),g in fm.groupby(['source','setting']):
 for old,new in [('F','FA'),('BF','BFA'),('D0','F'),('D0','A')]:
  u=g[g.model==old].set_index('forest');v=g[g.model==new].set_index('forest');ck(u.index.equals(v.index))
  for metric in ['mse','ce','F_beta_mae','A_beta_mae','concordance']:
   dif=(v[metric]-u[metric]) if metric=='concordance' else (u[metric]-v[metric]);gains.append(dict(source=k,setting=s,contrast=old+'_'+new,metric=metric,mean_gain=float(dif.mean()),positive=int((dif>1e-12).sum()),forests=len(dif)))
pd.DataFrame(gains).to_csv(O/'gains.csv',index=False)
# Independent elementary aggregation verification, fixed subset of every setting/model, all forest rows.
for r in fm.itertuples():
 sub=PRED[(PRED.source==r.source)&(PRED.setting==r.setting)&(PRED.model==r.model)&(PRED.forest==r.forest)];groups=[h for _,h in sub.groupby('condition')];direct=np.mean([sum((x.observed-x.predicted)**2 for x in h.itertuples())/len(h) for h in groups]);close(direct,r.mse);close(np.mean([sum(h.ce)/len(h) for h in groups]),r.ce)
for r in sm.itertuples():
 sub=fm[(fm.source==r.source)&(fm.setting==r.setting)&(fm.model==r.model)];close(sum(sub.mse)/len(sub),r.mse);close(sum(sub.ce)/len(sub),r.ce)
# More transparent support: report actual roster per primary source, method region counts.
primary={}
for k in sources:
 d=dsets[(k,5,3)];s=sm[(sm.source==k)&(sm.setting=='forest_c5_n3_l0.1')];primary[k]={'rows':len(d),'taxa':int(d.species.nunique()),'forests':int(d.forest.nunique()),'regions':sorted(d.region.unique().tolist()),'counts_by_forest':d.groupby('forest').size().to_dict(),'models':s.to_dict('records')}
receipt={'status':'COMPLETE_RECORDED_PAIR_TRANSFER_NO_CALIBRATION','protocol':'8c5325899cf534954266543254b7bb9e54555972','source_hashes':PINS,'source_m1_rows':332,'matched_M1_rows':116,'common_traits':164,'B4_rows':72,'shared_capture_source_rows':len(overlap),'identical_shared_counts':int(overlap.equal_counts.sum()),'primary':primary,'geometry':geom_result,'cross_method_overlap':sorted(set(dsets[('acoustic',5,3)].species)&set(dsets[('capture',5,3)].species)),'prediction_rows':len(PRED),'beta_rows':len(BETA),'checks':checks,'max_numeric_discrepancy':maxerr,'promotion':False,'scope':'Old archived data, known held margins, observed strata not actual flight heights, no calibrated detection or geography.'}
(O/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k!='primary'},indent=2));print(sm[sm.setting.eq('forest_c5_n3_l0.1')].to_string(index=False));print(pd.DataFrame(gains).query("setting=='forest_c5_n3_l0.1' and contrast in ['F_FA','BF_BFA'] and metric in ['mse','ce','concordance']").to_string(index=False))
