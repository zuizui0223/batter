import argparse,sys,importlib.util
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import logsumexp
from scipy.optimize import minimize
here=Path(__file__).resolve().parent
def load(name,path):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
if (here/'structure.py').exists():
 # previous structure imports run.py; provide local vertical module under that name
 sys.modules['run']=load('vertical',here/'vertical.py')
 st=load('structure',here/'structure.py')
else:st=load('structure',here.parent/'heldforest_structure_mixture/validate.py')
m=st.m;vert=st.vertical
MODELS={'history':[], 'guild':[], 'gap':['gap'], 'control':['canopy','density'], 'control_gap':['canopy','density','gap'], 'guild_wing':[], 'gap_wing':['gap']}
def design(t,k,cats):
 xs=[t.lp.to_numpy()];names=['lp']
 if k!='history':
  for cat in cats:xs.append((t.g==cat).astype(float).to_numpy());names.append(cat)
  for v in MODELS[k]:
   for cat in cats:xs.append((t.g==cat).astype(float).to_numpy()*t[v].to_numpy());names.append(v+':'+cat)
 if k in ['guild_wing','gap_wing']:
  w=t.wing.fillna(0).to_numpy();missing=t.wing.isna().astype(float).to_numpy()
  for cat in cats:
   mask=(t.g==cat).astype(float).to_numpy()
   xs.extend([mask*w,mask*missing]);names.extend(['wing:'+cat,'missing:'+cat])
   if k=='gap_wing':
    xs.append(mask*w*t.gap.to_numpy());names.append('gap:wing:'+cat)
 return np.column_stack(xs),names
def fit(t,k,cats,lam):
 X,names=design(t,k,cats);groups=[]
 for (f,p),g in t.groupby(['forest','panel']):
  groups.append((X[g.index],m.norm(g.rate),1/t[t.forest==f].panel.nunique()))
 def obj(b):
  loss=.5*lam*b@b;grad=lam*b
  for x,y,w in groups:
   z=x@b;z-=logsumexp(z);loss-=w*y@z;grad+=w*x.T@(np.exp(z)-y)
  return loss,grad
 opt=minimize(obj,np.zeros(X.shape[1]),jac=True,bounds=[(0,None)]+[(None,None)]*(X.shape[1]-1),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-8,'maxiter':3000})
 gr=obj(opt.x)[1];gr[0]=min(0,gr[0]) if opt.x[0]<1e-8 else gr[0];assert np.max(abs(gr))<1e-5
 return opt.x,names
def scores(g,w,q):
 y=m.norm(g.rate);qo=g.observed_q.to_numpy();u=w*q;l=w*(1-q);uo=y*qo;lo=y*(1-qo)
 ret=[]
 # contributions of group to total joint species-layer mass error, sum across groups equals joint TV
 for cat in sorted(g.g.unique()):
  i=(g.g==cat).to_numpy()
  rec=dict(group=cat,n=i.sum(),jointTV=.5*(abs(u[i]-uo[i]).sum()+abs(l[i]-lo[i]).sum()),share_error=abs(w[i].sum()-y[i].sum()),upper_share_error=abs(u[i].sum()/w[i].sum()-uo[i].sum()/y[i].sum()))
  ret.append(rec)
 return ret
def main():
 ap=argparse.ArgumentParser()
 for x in ['capture','decisions','coverage','env','guild','out']:ap.add_argument('--'+x,required=True)
 a=ap.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
 c=st.prep(pd.read_csv(a.capture).query('use==True'),pd.read_csv(a.decisions),pd.read_csv(a.coverage));e=pd.read_csv(a.env);gl=pd.read_csv(a.guild).fillna('')
 rows=[];coefs=[];cov=[];preds=[]
 scenarios=[('main',5,'shot',.25,'all'),('ten',10,'shot',.25,'all'),('grid',5,'grid',.25,'all'),('exact',5,'shot',.25,'exact'),('native',5,'shot',.25,'native'),('mode_only',5,'shot',.25,'mode'),('ridge_low',5,'shot',.05,'all'),('ridge_high',5,'shot',1.,'all')]
 for scen,minn,agg,lam,mode in scenarios:
  E=e[e.aggregation==agg].set_index('forest');cc=c[c.U+c.L>=minn].copy();h=cc[cc.forest.isin(E.index)][['forest','sp']].drop_duplicates().assign(H=1.)
  t=vert.forecast(c,h,None,minn)
  t=t.groupby(['forest','panel']).filter(lambda g:len(g)>=3 and min(g.U.sum(),g.L.sum())>0)
  if scen=='main':assert len(t)==200 and t.forest.nunique()==9 and t.panel.nunique()==11 and t.sp.nunique()==76
  t=t.merge(gl,on='sp',validate='m:1');t['g']=t.guild
  if mode=='exact':t.loc[t.quality=='genus_consensus','g']='unknown'
  if mode=='mode':t.loc[~t.quality.isin(['species_mode','archive_mode']),'g']='unknown'
  if mode=='native':t.loc[t.native_group!='','g']=t.loc[t.native_group!='','native_group']
  for f in sorted(t.forest.unique()):
   tr=m.features(t[t.forest!=f],cc,f);te=m.features(t[t.forest==f],cc,f)
   trf=sorted(tr.forest.unique());assert f not in trf
   ks=['canopy','gap','density'];mu=E.loc[trf,ks].mean();sd=E.loc[trf,ks].std(ddof=0);assert (sd>0).all()
   ee=(E[ks]-mu)/sd
   tr=tr.merge(ee,left_on='forest',right_index=True).reset_index(drop=True);te=te.merge(ee,left_on='forest',right_index=True).reset_index(drop=True)
   cats=sorted(tr.g.unique());fd={k:fit(tr,k,cats,lam) for k in MODELS}
   for k,(b,names) in fd.items():
    for n,v in zip(names,b):coefs.append(dict(scenario=scen,forest=f,model=k,parameter=n,value=v))
   for p,g in te.groupby('panel'):
    for cat,v in g.groupby('g'):cov.append(dict(scenario=scen,forest=f,panel=p,group=cat,rows=len(v),species=v.sp.nunique(),captures=(v.U+v.L).sum(),wing=v.wing.notna().sum()))
    for k in list(MODELS)+['oracle']:
     def predict(x):
      if k=='oracle':return m.norm(x.rate),x.observed_q.to_numpy()
      X,_=design(x,k,cats);z=X@fd[k][0];return np.exp(z-logsumexp(z)),x.blend.to_numpy()
     w,q=predict(g)
     for sp,ww,qq in zip(g.sp,w,q):preds.append(dict(scenario=scen,forest=f,panel=p,sp=sp,model=k,weight=ww,q=qq))
     a=m.score(g,w,q,'composition');rows.append(dict(scenario=scen,forest=f,panel=p,group='ALL',model=k,axis='composition',n=len(g),**a))
     for rec in scores(g,w,q):rows.append(dict(scenario=scen,forest=f,panel=p,model=k,axis='composition',**rec))
     # Whole wing-known panel and within-guild conditional functional errors
     z=g.dropna(subset=['wing'])
     if len(z)>=3 and np.ptp(z.wing)>1e-12 and min(z.U.sum(),z.L.sum())>0:
      wz,qz=predict(z);a=m.score(z,wz,qz,'wing')
      rows.append(dict(scenario=scen,forest=f,panel=p,group='ALL',model=k,axis='wing',n=len(z),**a))
      yz=m.norm(z.rate);qoz=z.observed_q.to_numpy();trait=z.wing.to_numpy()
      # group contributions to total wing moment by stratum, on entire trait support
      for cat,v in z.groupby('g'):
       idx=(z.g==cat).to_numpy()
       # normalize within stratum across full trait-known roster, not within guild
       up=m.norm(wz*qz);lo=m.norm(wz*(1-qz));uo=m.norm(yz*qoz);lobs=m.norm(yz*(1-qoz))
       moment=(abs((up[idx]-uo[idx])@trait[idx])+abs((lo[idx]-lobs[idx])@trait[idx]))/2
       rows.append(dict(scenario=scen,forest=f,panel=p,group=cat,model=k,axis='moment',n=len(v),moment_error=moment))
       if len(v)>=3 and min(v.U.sum(),v.L.sum())>0 and np.ptp(v.wing)>1e-12:
        wv,qv=predict(v);aa=m.score(v,wv,qv,'wing')
        rows.append(dict(scenario=scen,forest=f,panel=p,group=cat,model=k,axis='wing',n=len(v),**aa))
 r=pd.DataFrame(rows);mets=[v for v in r if v not in ['scenario','forest','panel','group','model','axis','n']]
 assert r.query("model=='oracle'")[mets].max().max()<1e-10
 keys=['scenario','group','axis','model'];f=r.groupby(keys+['forest'])[mets].mean().reset_index()
 comps=[]
 for (sc,cat,axis),g in f.groupby(['scenario','group','axis']):
  for metric in mets:
   w=g.pivot(index='forest',columns='model',values=metric)
   for base,alt in [('history','guild'),('history','gap'),('guild','gap'),('control','control_gap'),('guild_wing','gap_wing'),('gap','gap_wing')]:
    z=(w[base]-w[alt]).dropna()
    if len(z)==0:continue
    b=np.random.default_rng(20261221).choice(z.to_numpy(),(10000,len(z)),replace=True).mean(1)
    comps.append(dict(scenario=sc,group=cat,axis=axis,metric=metric,base=base,alt=alt,forests=len(z),base_loss=w.loc[z.index,base].mean(),alt_loss=w.loc[z.index,alt].mean(),gain=z.mean(),wins=(z>1e-12).sum(),delete_min=min((z.sum()-z)/(len(z)-1)) if len(z)>1 else np.nan,lo=np.quantile(b,.025),hi=np.quantile(b,.975)))
 for name,x in [('panel_metrics',r),('forest_metrics',f),('comparisons',pd.DataFrame(comps)),('coverage',pd.DataFrame(cov)),('coefficients',pd.DataFrame(coefs)),('predictions',pd.DataFrame(preds))]:x.to_csv(out/(name+'.csv'),index=False)
 x=pd.DataFrame(comps)
 print(x.query("scenario=='main' and ((base=='guild' and alt=='gap') or (base=='guild_wing' and alt=='gap_wing')) and metric in ['layerTV','F_error','gap_error','jointTV','moment_error']").round(6).to_string(index=False))
 print('PASS oracle, nine forest roster, train-only scaling and optimization')
if __name__=='__main__':main()
