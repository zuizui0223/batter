import sys,json,hashlib,io,zipfile,os
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import softmax
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from pyproj import Transformer
import rasterio
from rasterio.transform import Affine
HERE=Path(__file__).resolve().parent;ROOT=Path(os.environ.get('FD_INPUTS','/mnt/data')); OUT=HERE/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'fd2'));import run as old
sys.path.insert(0,str(HERE.parent));from vertical_fd import fd
traits,r,e,tree,obs=old.load_inputs(ROOT);names,M,meta=old.membership(r,e,traits,tree)
p=ROOT/'v83-environment.zip';assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()=='843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7'
with zipfile.ZipFile(p) as z:
 assert z.testzip() is None;b=z.read('native_environment_cache.npz');assert hashlib.sha256(b).hexdigest()=='6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf';c=np.load(io.BytesIO(b))
 for k in ['row','col','region','regions']:assert np.array_equal(c[k],e[k])
 H=np.expm1(c['values'][:,0]);assert 6<H.min()<6.1 and 78<H.max()<79
T=old.T;V=e['mean_PAVD'];A=np.arange(17)*5.;R=np.arange(17)/16

def overlap(h):
 ed=h[:,None]*R
 return np.maximum(0,np.minimum(ed[:,1:,None],A[None,None,1:])-np.maximum(ed[:,:-1,None],A[None,None,:-1]))/(h[:,None,None]/16)
def density(h,v):return np.einsum('nra,na->nr',overlap(h),v)/.1
Denv=density(H,V);meanD=Denv.mean(0);assert np.isfinite(Denv).all()
tr=Transformer.from_crs(4326,6933,always_xy=True);er=e['transform'];coord={'Bernard':(-59.727778,-2.407222),'Mocoa':(-76.631388889,1.0877777778),'Ingle':(121.216667,14.15)};siteD={};siteH={}
for s,(lon,lat) in coord.items():
 x,y=tr.transform(lon,lat);rr=int(np.floor((y-er[5])/er[4]));cc=int(np.floor((x-er[2])/er[0]));j=np.flatnonzero((e['row']==rr)&(e['col']==cc))
 if len(j):
  h=old.SITE[s][0] if s!='Mocoa' else H[j[0]];siteH[s]=float(h);siteD[s]=density(np.array([h]),V[j])[0]
print('RH98',H.min(),H.max(),'siteH',siteH,flush=True);assert set(siteD)=={'Bernard','Mocoa'}
old.SITE['Mocoa']=(siteH['Mocoa'],*old.SITE['Mocoa'][1:]);obs2=obs[obs.site.isin(siteD)].copy()
def fit4(train,pred,with_density):
 ns=sorted(train.species.unique());n=len(ns);ix={s:i for i,s in enumerate(tree['names'])};a=[ix[s] for s in ns];b=[ix[s] for s in pred];K=tree['cov'][np.ix_(a,a)];Ki=np.linalg.inv(K);xt=np.log(traits.loc[ns,old.COLS].to_numpy());mu=xt.mean(0);sd=xt.std(0);sd=np.where(sd>1e-8,sd,1);z=(xt-mu)/sd;zp=(np.log(traits.loc[pred,old.COLS].to_numpy())-mu)/sd
 X=np.column_stack([np.ones(n),np.eye(n),z]);Xp=np.column_stack([np.ones(len(pred)),tree['cov'][np.ix_(b,a)]@Ki,zp]);ind=np.array([ns.index(s) for s in train.species]);xo=X[ind];zz=z[ind,0];dd=np.stack([siteD[s] for s in train.site]);ops=np.stack([old.operator(s,'reference') for s in train.site]);y=(train.high/(train.high+train.low)).to_numpy();cnt=train.site.value_counts();w=np.array([1/len(cnt)/cnt[s] for s in train.site]);p=X.shape[1]+2*with_density
 F=xo[:,None,:]*T[None,:,None]
 if with_density:F=np.concatenate([F,dd[:,:,None],(zz[:,None]*dd)[:,:,None]],axis=2)
 P=np.eye(p);P[1:1+n,1:1+n]=Ki
 def objective(beta):
  q=softmax(F@beta,axis=1);m=np.einsum('nkh,nh->nk',ops,q);pr=np.clip(m[:,1]/m.sum(1),1e-15,1-1e-15);loss=-np.sum(w*(y*np.log(pr)+(1-y)*np.log1p(-pr)))+.025*beta@P@beta
  ef=np.einsum('nkh,nh,nhp->nkp',ops,q,F)/m[:,:,None];g=np.einsum('n,np->p',w*(pr-y),ef[:,1]-ef[:,0])+.05*P@beta;return loss,g
 res=minimize(objective,np.zeros(p),jac=True,method='BFGS',options={'gtol':1e-10,'maxiter':2000});val,g=objective(res.x);assert abs(g).max()<1e-7
 s=Xp@res.x[:X.shape[1]];d=(res.x[-2]+res.x[-1]*zp[:,0]) if with_density else np.zeros(len(pred));return s,d,dict(train=ns,parameters=res.x.tolist(),mu=mu.tolist(),sd=sd.tolist(),objective=val,maxgrad=float(abs(g).max()))
score=[]
for site in sorted(siteD):
 test=obs2[obs2.site==site];train=obs2[obs2.site!=site]
 for model in ['P3','P4']:
  s,d,_=fit4(train,list(test.species),model=='P4');q=softmax(s[:,None]*T+d[:,None]*siteD[site],axis=1);score.append(dict(site=site,model=model,loss=old.heldscore(test,q,'reference')))
scores=pd.DataFrame(score);scores.to_csv(OUT/'held_study.csv',index=False);print(scores,flush=True);agg=scores.groupby('model').loss.mean();assert abs(agg['P3']-.5154954455)<2e-5 and abs(agg['P4']-.5193341755)<2e-5,agg
s3,d3,par3=fit4(obs2,list(names),False);s4,d4,par4=fit4(obs2,list(names),True)
past=np.load(HERE.parent/'fd2/results/relative_profiles_and_fd.npz');assert np.array_equal(past['species'],names) and np.array_equal(past['cell'],meta.cell)
q3=past['q'][2];q2=softmax(s3[:,None]*T,axis=1);qflat=softmax(s4[:,None]*T,axis=1);qmean=softmax(s4[:,None]*T+d4[:,None]*meanD,axis=1);q0=np.full_like(q3,1/16)
X=np.log(traits[old.COLS].to_numpy());Z=(np.log(traits.loc[names,old.COLS].to_numpy())-X.mean(0))/X.std(0);DD=cdist(Z,Z)
ra=r['transform'];xx=er[2]+(e['col']+.5)*er[0];yy=er[5]+(e['row']+.5)*er[4];ii=np.floor((yy-ra[5])/ra[4]).astype(int)*r['shape'][1]+np.floor((xx-ra[2])/ra[0]).astype(int);order=np.argsort(ii,kind='stable');unique,starts,counts=np.unique(ii[order],return_index=True,return_counts=True);group={i:order[start:start+n] for i,start,n in zip(unique,starts,counts)}
ks=['P0','P3three','P3two','P4flat','P4mean','P4local'];G=np.zeros((len(meta),len(ks),2,4));LQ=np.full((len(meta),len(ks),2,16),np.nan);LM=np.zeros_like(LQ);LC=np.full(LQ.shape+(3,),np.nan);auditerr=0.;auditn=0;rng=np.random.default_rng(20261204);samp=set(rng.choice(np.flatnonzero(meta.n_species>=5),40,replace=False));masserr=0.;mincontract=1.;natmeanH=[];natcvH=[]
for i,cell in enumerate(meta.cell):
 jj=group[cell];si=np.flatnonzero(M[i]);n=len(si);assert len(jj)==meta.native_cells.iloc[i];hh=H[jj];natmeanH.append(hh.mean());natcvH.append(hh.std()/hh.mean());B=overlap(hh);assert np.max(abs(B.sum(2)-1))<1e-12;bm=B.mean(0);d=DD[np.ix_(si,si)];z=Z[si];local=softmax(s4[si][None,:,None]*T[None,None,:]+d4[si][None,:,None]*Denv[jj,None,:],axis=2)
 for k,q in enumerate([q0[si],q3[si],q2[si],qflat[si],qmean[si],local.mean(0)]):
  qa=q@bm if k!=5 else (local@B).mean(0);masserr=max(masserr,float(abs(q.sum(1)-1).max()),float(abs(qa.sum(1)-1).max()))
  for h,v in enumerate([q,qa]):
   o=fd(v,np.ones(n),d,z);G[i,k,h]=[o['gamma'],o['alpha'],o['beta'],o['beta_fraction']];LQ[i,k,h]=o['within'];LM[i,k,h]=o['w'];LC[i,k,h]=o['cwm']
  if k!=5:mincontract=min(mincontract,G[i,k,0,2]-G[i,k,1,2])
  if i in samp:
   use=np.broadcast_to(q,(len(jj),n,16)) if k!=5 else local;direct=np.zeros_like(qa)
   for hn,qp in zip(hh,use):
    for s,qs in enumerate(qp):direct[s]+=np.diff(np.interp(A,np.linspace(0,hn,17),np.r_[0,np.cumsum(qs)]))/len(jj)
   joint=direct/n;w=joint.sum(0);al=sum(float(joint[:,h]@d@joint[:,h]/w[h]) for h in range(16) if w[h]>0);ga=d.mean();auditerr=max(auditerr,float(abs(direct-qa).max()),abs(ga-G[i,k,1,0]),abs(al-G[i,k,1,1]));auditn+=3
 if i%1000==0:print('cell',i,flush=True)
assert mincontract>-1e-10 and masserr<1e-10 and auditerr<1e-10 and G[:,0,:,2].max()<1e-10 and abs(G[:,:,:,0]-G[:,0:1,0:1,0]).max()<1e-12
prev=pd.read_csv(HERE.parent/'fd2/results/cells.csv');assert np.array_equal(prev.cell,meta.cell);replay=np.nanmax(abs(prev.P3_reference_fraction-G[:,1,0,3]));assert replay<1e-10
out=meta.copy();out['H_mean_m']=natmeanH;out['H_cv']=natcvH;out['primary_support']=out.n_species>=5
for j,k in enumerate(ks):
 for hi,h in enumerate(['rel','abs']):
  for metric,mi in [('gamma',0),('alpha',1),('beta',2),('fraction',3)]:out[f'{k}_{h}_{metric}']=G[:,j,hi,mi]
for h in ['rel','abs']:
 out[f'density_spatial_{h}']=out[f'P4local_{h}_fraction']-out[f'P4mean_{h}_fraction'];out[f'density_total_{h}']=out[f'P4local_{h}_fraction']-out[f'P4flat_{h}_fraction'];out[f'refit_{h}']=out[f'P4local_{h}_fraction']-out[f'P3two_{h}_fraction']
out['geometry_P3three']=out.P3three_abs_fraction-out.P3three_rel_fraction
out.to_csv(OUT/'cells.csv',index=False);use=out.primary_support.to_numpy();p=out[use];cols=[f'{k}_{h}_fraction' for k in ks for h in ['rel','abs']]+['geometry_P3three','density_spatial_rel','density_spatial_abs','density_total_rel','density_total_abs','refit_rel','refit_abs'];reg=p.groupby('region')[cols].mean();reg['cells']=p.groupby('region').size();reg.to_csv(OUT/'regional.csv');summary={k:float(p[k].mean()) for k in cols};comparisons={}
for a,b in [('P3three_rel_fraction','P3three_abs_fraction'),('P3two_rel_fraction','P4local_rel_fraction'),('P4mean_rel_fraction','P4local_rel_fraction'),('P4mean_abs_fraction','P4local_abs_fraction'),('P4flat_rel_fraction','P4local_rel_fraction')]:
 delta=p[b]-p[a];top=lambda c:set(p.iloc[np.lexsort((p.cell.to_numpy(),-p[c].to_numpy()))[:int(np.ceil(.1*len(p)))]].cell);t1,t2=top(a),top(b);comparisons[a+'__'+b]={'rho':float(spearmanr(p[a],p[b]).statistic),'jaccard':len(t1&t2)/len(t1|t2),'mean_delta':float(delta.mean()),'mean_abs_delta':float(abs(delta).mean()),'p05_p95':np.quantile(delta,[.05,.95]).tolist(),'positive_share':float((delta>1e-12).mean())}
fields={k:out[k].to_numpy() for k in cols};fields['H_mean_m']=out.H_mean_m.to_numpy();fields['H_cv']=out.H_cv.to_numpy()
for h in range(16):
 for k,j in [('P3three',1),('P4local',5)]:fields[f'{k}_abs_{h*5:02d}_{(h+1)*5:02d}m_Q']=LQ[:,j,1,h];fields[f'{k}_abs_{h*5:02d}_{(h+1)*5:02d}m_mass']=LM[:,j,1,h]
with rasterio.open(OUT/'FD3_absolute_structure.tif','w',driver='GTiff',height=int(r['shape'][0]),width=int(r['shape'][1]),count=len(fields),dtype='float32',crs='EPSG:6933',transform=Affine(*ra),nodata=np.nan,compress='deflate') as ds:
 for b,(k,v) in enumerate(fields.items(),1):
  arr=np.full(tuple(r['shape']),np.nan,np.float32);arr[out.row[use],out.col[use]]=v[use];ds.write(arr,b);ds.set_band_description(b,k)
with rasterio.open(OUT/'FD3_absolute_structure.tif') as ds:
 for b,(k,v) in enumerate(fields.items(),1):assert np.array_equal(ds.read(b)[out.row[use],out.col[use]],v[use].astype(np.float32),equal_nan=True)
np.savez_compressed(OUT/'layer_metrics.npz',cell=meta.cell.to_numpy(),models=np.array(ks),coordinate=np.array(['relative','absolute']),relative_edges=R,absolute_edges_m=A,layer_Q=LQ,layer_mass=LM,layer_CWM=LC,metrics=G)
receipt=dict(status='COMPLETE_SCENARIO_ABSOLUTE_AND_STRUCTURE_SENSITIVITY_NO_PROMOTION',species=len(names),cells=len(meta),primary_cells=int(use.sum()),site_H=siteH,held_study_mean=agg.to_dict(),model_parameters={'P3two':par3,'P4':par4},density_mean=meanD.tolist(),summary=summary,comparisons=comparisons,checks=dict(mass_error=masserr,FD2_replay=replay,uniform_beta=float(G[:,0,:,2].max()),min_contraction=mincontract,independent_checks=auditn,max_direct_error=auditerr,raster_bands=len(fields)),limits=['Actual RH98 and PAVD; scenario use conditional within RH98, equal mapped species weights.','P4 two-site refit failed held-study gain; maps are sensitivity not calibrated biological predictions.','P4local-P4mean isolates spatial density variation at fixed P4 coefficients; P4local-P4flat includes common vertical density profile effect.','FD uses predictor flight traits; no independent FD validation.','PHYLACINE coarse map only; local native species rosters not observed.'])
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in receipt.items() if k!='model_parameters'},indent=2),flush=True);print(reg.to_string(),flush=True)
