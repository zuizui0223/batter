import argparse,sys,sqlite3,zipfile,io,base64,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import logsumexp
from scipy.optimize import minimize
here=Path(__file__).resolve().parent
for folder in [here.parent/'heldforest_local_mixture',here.parent/'heldforest_horizontal_wing_fd']:sys.path.append(str(folder))
if (here/'mixture.py').exists():
 import mixture as m
else:
 import importlib.util
 spec=importlib.util.spec_from_file_location('m',here.parent/'heldforest_local_mixture/run.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
if (here/'run.py').exists():import run as vertical
else:
 spec=importlib.util.spec_from_file_location('vertical',here.parent/'heldforest_horizontal_wing_fd/run.py');vertical=importlib.util.module_from_spec(spec);spec.loader.exec_module(vertical)

def guilds(d,blob):
 con=sqlite3.connect(':memory:');con.deserialize(zipfile.ZipFile(io.BytesIO(blob)).read('BatVerticalDB_v0.9_design.sqlite'))
 g=pd.read_sql("select taxon_key, value as native from trait_source_values where source='functional' and source_field='guild'",con)
 assert g.taxon_key.is_unique
 cols=['det_fruit','det_nect','det_inv','det_vend','det_vect','det_vfish','det_vunk','det_scav','det_seed','det_plantother']
 x=d[['taxon_key']+cols].drop_duplicates();assert x.taxon_key.is_unique
 y=x[cols]; vals=np.column_stack([y.det_fruit,y.det_nect,y.det_inv,y[['det_vend','det_vect','det_vfish','det_vunk','det_scav']].sum(axis=1,min_count=5)])
 names=np.array(['fruit','nectar','invertebrate','vertebrate'])
 ok=y.notna().all(axis=1)&np.isclose(y.sum(axis=1),100)
 wins=vals>=50
 x['diet']=np.where(ok,np.where(wins.sum(1)==1,names[wins.argmax(1)],'mixed'),'unknown')
 return x[['taxon_key','diet']].merge(g,on='taxon_key',how='left').fillna({'native':'unknown'}).rename(columns={'taxon_key':'sp'})

def makeX(t,model,env,diet,native):
 X=[t.lp.to_numpy()]; names=['lp']
 if model=='history_cal':return np.column_stack(X),names
 use_diet=model!='native';use_native=model!='diet'
 cats=[]
 if use_diet:cats += [('diet',v,(t.diet==v).astype(float).to_numpy()) for v in diet]
 if use_native:cats += [('native',v,(t.native==v).astype(float).to_numpy()) for v in native]
 for group,v,x in cats:X.append(x);names.append(group+':'+v)
 keys={'canopy':['canopy'],'gap':['gap'],'density':['density'],'full':['canopy','gap','density']}.get(model,[])
 for k in keys:
  for group,v,x in cats:X.append(x*t[k].to_numpy());names.append(k+':'+group+':'+v)
 return np.column_stack(X),names

def fit(t,model,env,diet,native,lam):
 X,names=makeX(t,model,env,diet,native)
 groups=[]
 for (f,p),g in t.groupby(['forest','panel']):
  groups.append((X[g.index],m.norm(g.rate),1/t[t.forest==f].panel.nunique()))
 def fg(b):
  loss=.5*lam*b@b;grad=lam*b
  for x,y,w in groups:
   a=x@b;a-=logsumexp(a);loss-=w*y@a;grad+=w*x.T@(np.exp(a)-y)
  return loss,grad
 opt=minimize(fg,np.zeros(X.shape[1]),jac=True,bounds=[(0,None)]+[(None,None)]*(X.shape[1]-1),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-8,'maxiter':2000})
 grad=fg(opt.x)[1];grad[0]=min(grad[0],0) if opt.x[0]<1e-8 else grad[0]
 assert np.max(np.abs(grad))<1e-5,(opt.message,grad)
 return opt.x,names

def prep(c,d,coverage):
 c=c.merge(d.query("method=='capture' and binomial_archive_key==1 and count_total>=5")[['panel_id','taxon_key','archive_zero_unverified']],left_on=['panel','sp'],right_on=['panel_id','taxon_key'],validate='1:1').rename(columns={'archive_zero_unverified':'flag'})
 cv=coverage[['taxon_key','v42']].rename(columns={'taxon_key':'sp','v42':'wing'})
 c=c.merge(cv,on='sp',how='left',validate='m:1');c.wing=np.log(c.wing.where(c.wing>0))
 for k in ['PF','AR']:
  x=d[['taxon_key',k]].dropna().drop_duplicates();assert x.taxon_key.is_unique
  c=c.merge(x.rename(columns={'taxon_key':'sp'}),on='sp',how='left',validate='m:1');c[k]=np.log(c[k].where(c[k]>0))
 for k in ['wing','PF','AR']:
  x=c[['sp',k]].dropna().drop_duplicates()[k];c[k]=(c[k]-x.mean())/x.std(ddof=0)
 return c

def main():
 ap=argparse.ArgumentParser()
 for arg in ['capture','decisions','pred','coverage','env','frozen','out']:ap.add_argument('--'+arg,required=True)
 a=ap.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
 blob=Path(a.frozen).read_bytes()
 if a.frozen.endswith('.b64'):blob=base64.b64decode(blob)
 assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
 d=pd.read_csv(a.decisions);c=prep(pd.read_csv(a.capture).query('use==True'),d,pd.read_csv(a.coverage))
 guild=guilds(d,blob);guild.to_csv(out/'guilds.csv',index=False)
 p=pd.read_csv(a.pred);env=pd.read_csv(a.env);assert not env.duplicated(['forest','aggregation']).any()
 env_keys=['canopy','gap','density']
 rows=[];coefs=[];cov=[];weights=[]
 models=['history_cal','diet','native','both','canopy','gap','density','full']
 for tag,agg,lam in [('main','shot',.25),('main','shot',.05),('main','shot',1.),('main','grid',.25),('ten','shot',.25),('verified_zero','shot',.25),('expanded','shot',.25)]:
  E=env[env.aggregation==agg].set_index('forest');cc=c[(c.U+c.L>=(10 if tag=='ten' else 5))&((c.flag==0) if tag=='verified_zero' else True)].copy()
  if tag=='expanded':
   hh=cc[cc.forest.isin(E.index)][['forest','sp']].drop_duplicates().assign(H=1.)
   t=vertical.forecast(c,hh,None,5)
  else:t=p[p.scenario==tag].copy()
  t=t[t.forest.isin(E.index)].groupby(['forest','panel']).filter(lambda g:len(g)>=3 and min(g.U.sum(),g.L.sum())>0)
  t=t.merge(guild,on='sp',how='left',validate='m:1').fillna({'diet':'unknown','native':'unknown'})
  for f in sorted(t.forest.unique()):
   tr=m.features(t[t.forest!=f],cc,f);te=m.features(t[t.forest==f],cc,f)
   trf=sorted(tr.forest.unique());assert f not in trf
   mu=E.loc[trf,env_keys].mean();sd=E.loc[trf,env_keys].std(ddof=0);assert (sd>0).all()
   ee=(E[env_keys]-mu)/sd
   tr=tr.merge(ee,left_on='forest',right_index=True).reset_index(drop=True);te=te.merge(ee,left_on='forest',right_index=True).reset_index(drop=True)
   diets=sorted(tr.diet.unique());natives=sorted(tr.native.unique())
   fitdata={k:fit(tr,k,E,diets,natives,lam) for k in models}
   for k,(b,names) in fitdata.items():
    for n,v in zip(names,b):coefs.append(dict(scenario=tag,agg=agg,penalty=lam,forest=f,model=k,parameter=n,value=v))
   for panel,g in te.groupby('panel'):
    cov.append(dict(scenario=tag,agg=agg,penalty=lam,forest=f,panel=panel,rows=len(g),captures=(g.U+g.L).sum(),training_forests=len(trf),diet_known=(g.diet!='unknown').sum(),native_known=(g.native!='unknown').sum()))
    for axis in ['composition','wing','AR','PF']:
     e=g if axis=='composition' else g.dropna(subset=[axis])
     if len(e)<3 or min(e.U.sum(),e.L.sum())<=0 or (axis!='composition' and np.ptp(e[axis])<=1e-12):continue
     for k in models+['oracle']:
      if k=='oracle':w=m.norm(e.rate);q=e.observed_q.to_numpy()
      else:
       X,_=makeX(e,k,E,diets,natives);z=X@fitdata[k][0];w=np.exp(z-logsumexp(z));q=e.blend.to_numpy()
      score=m.score(e,w,q,axis)
      rows.append(dict(scenario=tag,agg=agg,penalty=lam,forest=f,panel=panel,axis=axis,model=k,**score))
      if axis=='composition':
       for sp,v,o in zip(e.sp,w,m.norm(e.rate)):weights.append(dict(scenario=tag,agg=agg,penalty=lam,forest=f,panel=panel,sp=sp,model=k,weight=v,observed=o))
 a=pd.DataFrame(rows);mets=['TV','KL','layerTV','upper_error','F_error','gap_error','raoU_error','raoL_error'];assert a[a.model=='oracle'][mets].max().max()<1e-10
 keys=['scenario','agg','penalty','axis','model']
 f=a.groupby(keys+['forest'])[mets].mean().reset_index();s=f.groupby(keys)[mets].mean().reset_index();s['forests']=f.groupby(keys).forest.nunique().values
 comps=[]
 for keys1,g in f.query("model!='oracle'").groupby(['scenario','agg','penalty','axis']):
  for metric in (mets[:4] if keys1[-1]=='composition' else mets[4:]):
   w=g.pivot(index='forest',columns='model',values=metric)
   for base in ['history_cal','both']:
    for alt in models:
     if alt==base:continue
     z=(w[base]-w[alt]).dropna()
     if not len(z):continue
     bs=np.random.default_rng(20261220).choice(z.to_numpy(),(10000,len(z)),replace=True).mean(1)
     comps.append(dict(zip(['scenario','agg','penalty','axis'],keys1),metric=metric,base=base,alt=alt,forests=len(z),base_loss=w.loc[z.index,base].mean(),alt_loss=w.loc[z.index,alt].mean(),gain=z.mean(),wins=(z>1e-12).sum(),delete_min=min((z.sum()-z)/(len(z)-1)) if len(z)>1 else np.nan,lo=np.quantile(bs,.025),hi=np.quantile(bs,.975)))
 for name,tab in [('panel_metrics',a),('forest_metrics',f),('summary',s),('comparisons',pd.DataFrame(comps)),('coverage',pd.DataFrame(cov)),('coefficients',pd.DataFrame(coefs)),('weights',pd.DataFrame(weights))]:tab.to_csv(out/(name+'.csv'),index=False)
 print(s.query("scenario in ['main','expanded'] and agg=='shot' and penalty==.25 and axis in ['composition','wing']")[['scenario','axis','model','forests','TV','KL','layerTV','F_error','gap_error']].round(6).to_string(index=False))
 print('PASS oracle, holdout, source archive, optimizer checks')
if __name__=='__main__':main()
