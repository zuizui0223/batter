"""FD6: range-label affinity and independently held European recorded labels.
Run OPENBLAS_NUM_THREADS=1 python run_fd6.py with previous FD2/4/5 packages unpacked and source archives in /mnt/data.
"""
from pathlib import Path
import sys,json,io,zipfile,hashlib,itertools
import numpy as np,pandas as pd
from scipy.special import expit,logsumexp
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent; ROOT=P.parent; OUT=P/'results'; OUT.mkdir(exist_ok=True)
sys.path[:0]=[str(ROOT/'fd2'),str(ROOT)]
import run as base
from vertical_fd import fd
INPUT=Path('/mnt/data'); checks=0; maxerr=0.
def sha(p):return hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
def assert_close(a,b,tol=1e-10):
 global checks,maxerr
 e=float(np.max(np.abs(np.asarray(a)-np.asarray(b)))); checks+=np.size(a); maxerr=max(maxerr,e); assert e<tol,e
tr,r,e,tree,obs=base.load_inputs(INPUT); names,M,meta=base.membership(r,e,tr,tree); names=list(names); ix={s:i for i,s in enumerate(names)}; cid={c:i for i,c in enumerate(meta.cell)}
assert len(names)==245 and M.sum()==93531 and (M.sum(1)>=5).sum()==4537
z=zipfile.ZipFile(INPUT/'v83-environment.zip'); assert sha(INPUT/'v83-environment.zip')=='843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7' and z.testzip() is None
b=z.read('native_environment_cache.npz'); assert hashlib.sha256(b).hexdigest()=='6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf'; v=np.load(io.BytesIO(b));
for k in ['row','col','region','regions']:assert np.array_equal(v[k],e[k])
a=r['transform']; ea=e['transform']; x=ea[2]+(e['col']+.5)*ea[0]; y=ea[5]+(e['row']+.5)*ea[4]; rr=np.floor((y-a[5])/a[4]).astype(int);cc=np.floor((x-a[2])/a[0]).astype(int);ids=rr*r['shape'][1]+cc; ci,iv,cnt=np.unique(ids,return_inverse=True,return_counts=True);ind=np.searchsorted(ci,meta.cell);X=np.column_stack([np.bincount(iv,weights=v['values'][:,j])/cnt for j in range(11)])[ind]; assert np.isfinite(X).all()
C=[2,3,4,5,6,7,8]; S=C+[0,1,9]; feature_names=['log1p_RH98','lower_PAVD_fraction','BIO1','BIO4','BIO5','BIO6','BIO12','BIO15','cover','log1p_PAI','abs_lat'];
q=base.fit(obs,tr,tree,'P3','reference',names)[0]; pp=q[:,8:].sum(1); Q=np.column_stack([1-pp,pp]); Z=np.log(tr[base.COLS]); Z=(Z-Z.mean())/Z.std(ddof=0); Z=Z.loc[names].to_numpy();D=cdist(Z,Z)
A=np.load(ROOT/'fd2/results/relative_profiles_and_fd.npz');assert np.array_equal(A['species'],names);assert_close(q,A['q'][2]);
F=pd.read_csv(ROOT/'fd5/results/forest_features.csv'); F=F.query("setting=='primary' and roster=='M'").sort_values('forest').reset_index(drop=True); assert len(F)==9 and F.region.nunique()==1
pan=pd.read_csv(ROOT/'fd5/results/panel_features.csv');pan=pan.query("setting=='primary' and roster=='M'"); rows=pd.read_csv(ROOT/'fd4/b4_rows.tsv',sep='\t');rows['n']=rows.low+rows.high
obs_pan={}
for t in pan.itertuples():
 g=rows[(rows.forest==t.forest)&(rows.condition==t.condition)&(rows.n>=5)]; assert len(g)==t.n
 obs_pan.setdefault(t.forest,[]).append((t.condition,[ix[s] for s in g.species if s in ix and M[cid[int(t.cell)],ix[s]]],float(t.y)))
assert sum(len(s) for t in obs_pan.values() for _,s,_ in t)==61

def vfd(j,w):
 w=np.asarray(w);w=w/w.sum(); v=fd(Q[j],w,D[np.ix_(j,j)],Z[j]);joint=w[:,None]*Q[j]; mass=joint.sum(0);gamma=w@D[np.ix_(j,j)]@w;alpha=sum(joint[:,h]@D[np.ix_(j,j)]@joint[:,h]/mass[h] for h in range(2));assert_close(v['beta_fraction'],(gamma-alpha)/gamma);return v['beta_fraction'],v['gamma']

def scale(Xtr,Xte):
 mu=Xtr.mean(0);sd=Xtr.std(0);sd=np.where(sd>1e-12,sd,1);return (Xtr-mu)/sd,(Xte-mu)/sd

def binary_model(Xtr,Y,Xte,lam):
 # regional map membership logistic, fractional pseudocount at mean for finite intercept
 n=len(Y); p=(Y.sum(0)+.5)/(n+1);B=np.vstack([np.log(p/(1-p)),np.zeros((Xtr.shape[1],Y.shape[1]))]); Xt=np.column_stack([np.ones(n),Xtr]); Xe=np.column_stack([np.ones(len(Xte)),Xte]);pen=np.r_[0,np.full(Xtr.shape[1],lam)]
 for _ in range(60):
  p=expit(Xt@B);p0=expit(B[0]); G=Xt.T@(p-Y)/n+pen[:,None]*B; G[0]+=(p0-.5)/n
  if np.max(abs(G))<1e-9:break
  # Newton with backtracking to guarantee stable rare class convergence
  h=np.einsum('ni,ns,nj->sij',Xt,p*(1-p),Xt)/n;h[:,0,0]+=p0*(1-p0)/n;h+=np.diag(pen)[None,:,:];delta=np.linalg.solve(h,G.T[...,None])[...,0].T
  def loss(b):
   l=Xt@b;return (np.logaddexp(0,l)-Y*l).sum()/n+(np.logaddexp(0,b[0])-.5*b[0]).sum()/n+.5*(pen[:,None]*b*b).sum()
  old=loss(B);step=1.
  while step>1e-6 and loss(B-step*delta)>old+1e-12:step*=.5
  B-=step*delta
 assert np.max(abs(G))<1e-7
 return expit(Xe@B)

R=(meta.region=='South_America').to_numpy(); mr=meta.row.to_numpy();mc=meta.col.to_numpy();fi=np.array([cid[int(c)] for c in F.cell]); regs=np.flatnonzero(R);regsp=np.flatnonzero(M[R].any(0)); print('SA region',len(regs),len(regsp),flush=True)
def rpredict(held,model,lam):
 target=fi[list(held)]; mask=R.copy()
 for t in target:
  br=mr[t]//5*5;bc=mc[t]//5*5;mask &= ~((mr>=br-1)&(mr<=br+5)&(mc>=bc-1)&(mc<=bc+5))
 assert not mask[target].any(); Y=M[mask][:,regsp].astype(float)
 if model=='R0':s=np.ones((len(target),len(regsp)))
 elif model=='R1':s=np.broadcast_to((Y.sum(0)+.5)/(len(Y)+1),(len(target),len(regsp)))
 else:
  cl=C if model=='R2' else S;xx,xt=scale(X[mask][:,cl],X[target][:,cl]);s=binary_model(xx,Y,xt,lam)
 ans=[]
 for t,u in zip(target,s):
  j=regsp[M[t,regsp]];w=u[M[t,regsp]];w=w/w.sum();assert np.array_equal(j,np.flatnonzero(M[t])); assert_close(w.sum(),1); ans.append((j,w,len(Y)))
 return ans

rrout=[];pairs=[];rosterrows=[]
for lam in [.01,.1,1.]:
 for model in ['R0','R1','R2','R3']:
  if model in ['R0','R1'] and lam!=.1:continue
  for i in range(len(F)):
   j,w,ntrain=rpredict([i],model,lam)[0];f=F.iloc[i]; beta,gamma=vfd(j,w); wp=dict(zip(j,w));out=[];wobs=[]
   if model=='R0':assert_close(beta,f.fixedP3)
   for condition,s,y in obs_pan[f.forest]:
    a1=np.array([wp[k] for k in s]);a2=np.array([wp[k] for k in j if k not in s]); rank=float(np.mean((a1[:,None]>a2[None,:])+ .5*(a1[:,None]==a2[None,:]))) if len(a2) else np.nan
    beta_o=vfd(np.array(s),a1)[0] if len(s)>1 else np.nan
    out.append((-np.log(a1).mean(),a1.sum(),rank,abs(beta_o-y)));wobs.extend(s)
    for k in j:rosterrows.append(dict(forest=f.forest,condition=condition,model=model,lam=lam,species=names[k],weight=wp[k],detected=k in s))
   ll,mass,rank,aeo=np.nanmean(out,axis=0);rrout.append(dict(forest=f.forest,model=model,lam=lam,ntrain=ntrain,observed=f.y,predicted=beta,ae=abs(beta-f.y),gamma=gamma,roster_NLL=ll,roster_mass=mass,roster_AUC=rank,conditional_roster_beta_AE=aeo))
  for i,j in itertools.combinations(range(len(F)),2):
   p=[vfd(k,w)[0] for k,w,_ in rpredict([i,j],model,lam)];dy=F.y.iloc[j]-F.y.iloc[i];dp=p[1]-p[0];score=.5 if abs(dp)<1e-12 else float(np.sign(dp)==np.sign(dy));pairs.append(dict(forest1=F.forest.iloc[i],forest2=F.forest.iloc[j],model=model,lam=lam,score=score,observed_diff=dy,pred_diff=dp))
  print('SA',lam,model,flush=True)
Rout=pd.DataFrame(rrout);Pout=pd.DataFrame(pairs);Rout.to_csv(OUT/'SA_forests.csv',index=False);Pout.to_csv(OUT/'SA_pairs.csv',index=False);pd.DataFrame(rosterrows).to_csv(OUT/'SA_weights.csv',index=False)
RS=Rout.groupby(['lam','model']).agg(MAE=('ae','mean'),roster_NLL=('roster_NLL','mean'),roster_mass=('roster_mass','mean'),roster_AUC=('roster_AUC','mean'),conditional_roster_beta_AE=('conditional_roster_beta_AE','mean')).join(Pout.groupby(['lam','model']).score.mean().rename('pair_concordance')).reset_index();RS.to_csv(OUT/'SA_summary.csv',index=False);print(RS.to_string(index=False),flush=True)
# Europe: snapshot verified; aggregate one species x source x coarse cell x year.
z=zipfile.ZipFile(INPUT/'bat-gbif-snapshot.zip');assert sha(INPUT/'bat-gbif-snapshot.zip')=='9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5' and z.testzip() is None
report=json.loads(z.read('report.json')); assert report['extracted_records']==219960 and report['snapshot_species_count']==39
b=pd.read_csv(io.BytesIO(z.read('all_bat_species_cell_source_year.csv.gz')),compression='gzip');assert b.records.sum()==219960 and len(b)==27820
b['sp']=b.species.str.lower().str.replace(' ','_');cx=(b.cell_x+.5)*1000;cy=(b.cell_y+.5)*1000;br=np.floor((cy-a[5])/a[4]).astype(int);bc=np.floor((cx-a[2])/a[0]).astype(int);b['cell']=br*int(r['shape'][1])+bc;b['ci']=b.cell.map(cid);b['si']=b.sp.map(ix)
attr={'all_source_rows':len(b),'records':int(b.records.sum()),'source_taxa':b.sp.nunique(),'source_datasets':b.dataset_key.nunique()};b=b[b.ci.notna()&b.si.notna()].copy();b['ci']=b.ci.astype(int);b['si']=b.si.astype(int); b=b[meta.region.to_numpy()[b.ci]=='Europe'];attr['exact_name_and_europe_cell_rows']=len(b);b=b[M[b.ci,b.si]];attr['in_map_rows']=len(b);b=b.drop_duplicates(['ci','si','dataset_key','year']).copy();attr.update(dedup_rows=len(b),species=int(b.si.nunique()),cells=int(b.ci.nunique()),sources=int(b.dataset_key.nunique()))
def hashfold(s,n):return int(hashlib.sha256(str(s).encode()).hexdigest()[:8],16)%n
b['block']=[f'{mr[i]//5}:{mc[i]//5}' for i in b.ci]; b['geo_fold']=b.block.map(lambda k:hashfold(k,4));b['src_fold']=b.dataset_key.map(lambda k:hashfold(k,3));attr['blocks']=int(b.block.nunique()); print('Europe support',attr,flush=True)
# matrix for each source-cell-year pseudo-event; equivalent summed label likelihood
# unit weight equal species within pseudo-event, equal pseudo-event within source, equal source
es=np.flatnonzero(M[meta.region.eq('Europe')].any(0)); mp={k:i for i,k in enumerate(es)}; assert b.si.isin(es).all();
def make_events(df):
 groups=df.groupby(['dataset_key','ci','year'],sort=True);items=[];ys=[]
 for (src,ci,yr),g in groups:
  yt=np.zeros(len(es));yt[[mp[k] for k in g.si]]=1/len(g);items.append((src,ci,yr,g.geo_fold.iloc[0],g.src_fold.iloc[0]));ys.append(yt)
 ev=pd.DataFrame(items,columns=['source','ci','year','geo','src']); return ev,np.array(ys)
EV,Y=make_events(b);assert np.allclose(Y.sum(1),1)

def wt(ev):
 n=ev.source.value_counts();return np.array([1/len(n)/n[k] for k in ev.source])
def efit(train,test,model,lam):
 train=np.asarray(train);test=np.asarray(test);t=EV.iloc[train];u=EV.iloc[test];yy=Y[train]; w=wt(t); xt=X[t.ci];xu=X[u.ci]; mask=M[t.ci][:,es]; masku=M[u.ci][:,es]; assert np.all((yy==0)|mask)
 if model=='E0':return masku/masku.sum(1)[:,None],0.
 if model=='E1':xx=np.ones((len(t),1));xe=np.ones((len(u),1))
 else:
  cl=C if model=='E2' else S; xx,xe=scale(xt[:,cl],xu[:,cl]);xx=np.column_stack([np.ones(len(xx)),xx]);xe=np.column_stack([np.ones(len(xe)),xe])
 def loss(flat):
  B=flat.reshape(xx.shape[1],len(es));logit=xx@B;lg=np.where(mask,logit,-np.inf);ln=logsumexp(lg,axis=1);prob=np.exp(lg-ln[:,None]);obj=w@(ln-(yy*logit).sum(1))+.5*lam*np.sum(B**2); grad=xx.T@((prob-yy)*w[:,None])+lam*B;return obj,grad.ravel()
 opt=minimize(loss,np.zeros(xx.shape[1]*len(es)),jac=True,method='L-BFGS-B',options={'maxiter':500,'gtol':1e-9,'ftol':1e-13});v,g=loss(opt.x);err=float(np.max(abs(g))); assert err<2e-6,(opt.message,err)
 lg=np.where(masku,xe@opt.x.reshape(xx.shape[1],len(es)),-np.inf);pr=np.exp(lg-logsumexp(lg,axis=1)[:,None]);assert_close(pr.sum(1),np.ones(len(pr)));return pr,err
Erows=[];EF=[]
for gf,sf in itertools.product(range(4),range(3)):
 train=np.flatnonzero((EV.geo!=gf)&(EV.src!=sf));test=np.flatnonzero((EV.geo==gf)&(EV.src==sf));
 if not len(test):continue
 assert set(EV.iloc[train].source).isdisjoint(EV.iloc[test].source); assert set(b.block[b.geo_fold!=gf]).isdisjoint(b.block[b.geo_fold==gf]); assert len(train)>0
 for lam in [.005,.02,.1]:
  for model in ['E0','E1','E2','E3']:
   if model in ['E0','E1'] and lam!=.02:continue
   pr,err=efit(train,test,model,lam); yy=Y[test]; l=-(yy*np.log(np.maximum(pr,1e-300))).sum(1); w=wt(EV.iloc[test]); EF.append(dict(geo_fold=gf,src_fold=sf,model=model,lam=lam,ntrain=len(train),ntest=len(test),sources=EV.iloc[test].source.nunique(),NLL=w@l,grad=err))
   for i,z in zip(test,l): Erows.append(dict(event=i,source=EV.source.iloc[i],cell=int(meta.cell.iloc[EV.ci.iloc[i]]),geo_fold=gf,src_fold=sf,model=model,lam=lam,NLL=z))
 print('Europe fold',gf,sf,len(train),len(test),flush=True)
ER=pd.DataFrame(Erows);EF=pd.DataFrame(EF);ER.to_csv(OUT/'EU_event_scores.csv',index=False);EF.to_csv(OUT/'EU_folds.csv',index=False); src=ER.groupby(['lam','model','source'],as_index=False).NLL.mean();src.to_csv(OUT/'EU_source_scores.csv',index=False);ES=src.groupby(['lam','model']).NLL.agg(['mean','count']).reset_index();ES.to_csv(OUT/'EU_summary.csv',index=False);print(ES.to_string(index=False),flush=True)
# source-equal aggregation and exact replay of fold counts
for key,g in ER.groupby(['lam','model']):assert len(g)==len(EV) and g.event.nunique()==len(EV);assert_close(g.groupby('source').NLL.mean().mean(),ES[(ES.lam==key[0])&(ES.model==key[1])]['mean'].iloc[0]);
rs=RS[RS.lam==.1].set_index('model'); esum=ES[ES.lam==.02].set_index('model')['mean']; fg=EF[EF.lam==.02].pivot(index=['geo_fold','src_fold'],columns='model',values='NLL');
positive=int((fg.E3<fg.E2).sum());gates={'SA':False,'EU':bool(attr['sources']>=10 and attr['blocks']>=10 and esum.E3<min(esum.E0,esum.E1,esum.E2) and positive>=.75*len(fg) and all(ES[(ES.lam==l)&(ES.model=='E3')]['mean'].iloc[0]<ES[(ES.lam==l)&(ES.model=='E2')]['mean'].iloc[0] for l in [.005,.1]))}
# conditional European scenario map only if preregistered gate passes (not actual occupancy).
if gates['EU']:
 import rasterio
 from rasterio.transform import Affine
 # Full-source fit for all eligible forest cells via dummy prediction events; no target observations required.
 target=np.flatnonzero(meta.region.eq('Europe')&(meta.n_species>=5)); nold=len(EV); EV=pd.concat([EV,pd.DataFrame({'source':'MAP','ci':target,'year':0,'geo':-1,'src':-1})],ignore_index=True); pr,_=efit(np.arange(nold),np.arange(nold,len(EV)),'E3',.02)
 maps=[]
 for i,w in zip(target,pr):
  jj=es[w>0]; w=w[w>0]; bf,g=vfd(jj,w); b0,_=vfd(jj,np.ones(len(jj))); maps.append(dict(cell=int(meta.cell.iloc[i]),beta_weighted=bf,beta_equal=b0,gamma_weighted=g))
 ma=pd.DataFrame(maps);ma.to_csv(OUT/'EU_record_weighted_scenario.csv',index=False)
 with rasterio.open(OUT/'EU_record_weighted_scenario.tif','w',driver='GTiff',height=int(r['shape'][0]),width=int(r['shape'][1]),count=3,dtype='float32',crs='EPSG:6933',transform=Affine(*a),nodata=np.nan,compress='deflate') as dst:
  for k,col in enumerate(['beta_weighted','beta_equal','gamma_weighted'],1):
   ar=np.full(tuple(r['shape']),np.nan,np.float32);ar[mr[target],mc[target]]=ma[col];dst.write(ar,k);dst.set_band_description(k,col)
 with rasterio.open(OUT/'EU_record_weighted_scenario.tif') as ds:
  for k,col in enumerate(['beta_weighted','beta_equal','gamma_weighted'],1):assert_close(ds.read(k)[mr[target],mc[target]],ma[col].to_numpy(np.float32))
receipt={'status':'COMPLETE_FD6_DIAGNOSTIC','primary_SA_forests':len(F),'SA_regions':1,'SA_field_species_panel_in_map':61,'SA_field_species_panel_total':64,'SA_primary_beta_improvements_R3_vs_R0':int((Rout.query("lam==.1 and model=='R3'").set_index('forest').ae<Rout.query("lam==.1 and model=='R0'").set_index('forest').ae).sum()),'EU_support':attr,'EU_events':int(len(Y)),'EU_E3_positive_folds':positive,'EU_folds':len(fg),'gates':gates,'numerical_checks':int(checks),'max_replay_error':float(maxerr),'protocol_sha256':sha(P/'PROTOCOL.md'),'limits':['South America range-label model not local SDM; weights learned from mapped range, not observations.','European GBIF source is Europe only; records conditional on mapped support, not occupancy.','No target layer shares used. No independent validation of true height, no cross-continent transfer.','Source-equal record forecasts not necessarily abundance or comparable taxonomic detection.','No observed layers above RH98. No main branch changes.']};(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2),flush=True)
