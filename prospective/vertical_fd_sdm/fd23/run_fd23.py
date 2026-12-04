"""FD16: fixed-q scenario/evidence diagnostics and conditional Hellinger resolution bounds.
No refitting or posterior uncertainty. Run with pinned archives in /mnt/data.
"""
import sys,io,json,hashlib,zipfile,pathlib,importlib.util,math,itertools
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.optimize import linprog
from scipy.stats import spearmanr
import rasterio
from rasterio.transform import Affine
P=pathlib.Path(__file__).resolve().parent; DATA=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path('/mnt/data'); O=P/'results';O.mkdir(exist_ok=True)
PINS={'bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','bat_vertical_fd_FD4.zip':'d941acc5c552215ce85014cf0db99be58fa3e4b53c64bd5f7ad214c920413fbd','bat_vertical_fd_FD12.zip':'3224f03463f456023ee7f70a8847579587a65769b7aa5801e05d21b52edb77cf','bat_vertical_fd_FD13.zip':'b66f2d0afc9ba95c08247cf70e3055cce03a00576f406edbfa847ec3d8e50885','bat_vertical_fd_FD15.zip':'e7966759fd3e5370743b35e754fcd1ec944b4fdf7dd0848250de4c7ffc34af11','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','fd12-elton-pinned.zip':'808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd'}
Z={}
for n,h in PINS.items():
 p=DATA/n;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==h,n;z=zipfile.ZipFile(p);assert z.testzip() is None;Z[n]=z
z2,z4,z12,z13,z15,za,ze=Z.values()
def csv(z,n):return pd.read_csv(z.open(n))
def js(z,n):return json.loads(z.read(n))
def norm(s):return s.str.strip().str.lower().str.replace(r'\s+','_',regex=True)
checks=0;err=0.
def close(a,b,tol=1e-10):
 global checks,err
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b));ok=np.isfinite(a)&np.isfinite(b);v=float(np.max(np.abs(a[ok]-b[ok]))) if ok.any() else 0.;assert v<=tol,v;checks+=a.size;err=max(err,v)
def ck(v):
 global checks
 assert np.all(v);checks+=np.asarray(v).size
work=P/'inputs'/'fd2';work.mkdir(parents=True,exist_ok=True)
for n in ['run.py','b3_subset.json']:(work/n).write_bytes(z2.read(n))
spec=importlib.util.spec_from_file_location('fd2',work/'run.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
tr,r,e,tree,obs=m.load_inputs(DATA);names,M,meta=m.membership(r,e,tr,tree)
b=z2.read('results/relative_profiles_and_fd.npz');assert hashlib.sha256(b).hexdigest()=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf'
a=np.load(io.BytesIO(b),allow_pickle=False);ck(np.array_equal(names,a['species']));ck(np.array_equal(meta.cell,a['cell']));q=a['q'];sc=list(a['scenario_names']);ref=sc.index('P3_reference');p3=[i for i,k in enumerate(sc) if k.startswith('P3_')];close(q.sum(2),np.ones(q.shape[:2]));assert len(p3)==6
old2=csv(z2,'results/cells.csv');old12=csv(z12,'results/atlas_cells.csv');assert np.array_equal(meta.cell,old2.cell)
fx=np.log(tr[m.COLS]);F=(fx.loc[names].to_numpy()-fx.mean().to_numpy())/fx.std(ddof=0).to_numpy();Dfull=cdist(F,F);res2=m.evaluate(M,q[ref],Dfull,F);close(res2['fraction'],old2.P3_reference_fraction)
ac=csv(za,'candidate_table.csv');ac['species']=norm(ac.Species);ac=ac.set_index('species');assert len(ac)==329 and ac.index.is_unique;ax=np.log(ac[['PF','Band','Call  Dur']].to_numpy(float));A=pd.DataFrame((ax-ax.mean(0))/ax.std(0),index=ac.index)
el=pd.read_csv(ze.open('MamFuncDat.txt'),sep='\t',encoding='latin1');el=el[el.Scientific.notna()].copy();el['species']=norm(el.Scientific);el=el.set_index('species');assert len(el)==5400 and el.index.is_unique
dcols=['Diet-'+s for s in ['Inv','Vend','Vect','Vfish','Vunk','Scav','Fruit','Nect','Seed','PlantO']];ev=el[dcols].apply(pd.to_numeric,errors='coerce');valid=ev.notna().all(1)&ev.ge(0).all(1)&ev.le(100).all(1)&ev.sum(1).eq(100);abc=valid&el['Diet-Certainty'].eq('ABC');ep=ev/100
sound=np.isin(names,ac.index);diet=np.isin(names,el.index[abc]);common=sound&diet;assert (sound.sum(),diet.sum(),common.sum())==(153,226,146)
old_d=csv(z12,'results/diet_support.csv').set_index('species');ck(np.array_equal(old_d.loc[old_d.index.intersection(el.index),'primary'].to_numpy(bool),abc.loc[old_d.index.intersection(el.index)].to_numpy(bool)))
# Archive-specific coverage, not independent validation.
dev=set(obs.species);d4=csv(z4,'vertical_fd_sdm/fd4/results/primary_predictions.csv');ext=set(d4.species);assert len(dev)==12 and len(ext)==22;direct=dev|ext;genera={s.split('_')[0] for s in direct}
cls=np.array(['development' if s in dev else 'external_capture' if s in ext else 'same_genus' if s.split('_')[0] in genera else 'novel_genus' for s in names]);tx=np.log(tr.loc[sorted(dev),m.COLS].to_numpy());px=np.log(tr.loc[names,m.COLS].to_numpy());mean=tx.mean(0);sd=tx.std(0);tx=(tx-mean)/sd;px=(px-mean)/sd
box=((px>=tx.min(0)-1e-10)&(px<=tx.max(0)+1e-10)).all(1)
hull=[]
for v in px:
 lp=linprog(np.zeros(len(tx)),A_eq=np.vstack([np.ones(len(tx)),tx.T]),b_eq=np.r_[1,v],bounds=(0,None),method='highs');hull.append(lp.success)
hull=np.array(hull);ck(~hull|box)
fine=js(z12,'results/fine_receipt.json')['fine'];f0=set(fine['Alberdi_epp_order_incidence_projection']['roster'])|set(fine['Andriollo_PooledStool_order_incidence_projection']['roster']);f0|=set(js(z13,'results/new_sources_receipt.json')['lance']['atlas_acoustic_species']);assert len(f0)==10
host={s.lower().replace(' ','_') for s in js(z15,'results/receipt.json')['host_names']};f1=f0|(host&set(names[sound]));assert len(f1)==11 and f1<=set(names[sound])
fineok=np.isin(names,list(f1));species=pd.DataFrame({'species':names,'evidence_class':cls,'inside_trait_box':box,'inside_trait_hull':hull,'acoustic':sound,'diet_ABC':diet,'three_domains':common,'fine_diet_archive':fineok});species.to_csv(O/'species_support.csv',index=False)
sel0=M.sum(1)>=5;f=meta.loc[sel0].copy().reset_index(drop=True);MM=M[sel0];n=MM.sum(1);nco=MM[:,common].sum(1);sel=(nco>=5)&(nco/n>=.5);assert len(f)==4537 and sel.sum()==4042;f['n_common']=nco;f['admitted']=sel
for key,v in [('acoustic',sound),('diet_ABC',diet),('common',common),('fine_diet',fineok),('inside_box',box),('inside_hull',hull),('development',cls=='development'),('external_capture',cls=='external_capture'),('direct_archive',np.isin(cls,['development','external_capture'])),('same_genus',cls=='same_genus'),('novel_genus',cls=='novel_genus')]:f[key+'_share']=(MM@v.astype(int))/n
ck(np.allclose(f[['development_share','external_capture_share','same_genus_share','novel_genus_share']].sum(1),1))
f['n_fine_diet']=MM@fineok.astype(int);f['full_F_fraction']=res2['fraction'][sel0];f['P3_full_F_spread']=old2.loc[sel0,'P3_fraction_spread'].to_numpy()
cmeta=f.loc[sel].copy().reset_index(drop=True);C=MM[sel][:,common];Q=q[:,common];cn=names[common];F1=F[common];A1=A.loc[cn].to_numpy();P1=ep.loc[cn].to_numpy(float);close(P1.sum(1),np.ones(len(cn)));T1=np.sqrt(P1)/np.sqrt(2);DF=cdist(F1,F1);DA=cdist(A1,A1);L=cdist(T1,T1);U=np.sqrt(np.maximum(0,1-np.sqrt(P1[:,1:])@np.sqrt(P1[:,1:]).T));np.fill_diagonal(U,0);ck(U>=L-1e-12);ck(U<=1+1e-12)
def dn(d):return d[np.triu_indices(len(d),1)].mean()
D2=(DF/dn(DF)+DA/dn(DA))/2;D3=(DF/dn(DF)+DA/dn(DA)+L/dn(L))/3
# Maximal disjoint Inv refinement is a realizable scenario, not an estimate.
# Pairwise lower and upper bounds are generally relaxed (not jointly realizable).
dset={'F':DF,'A':DA,'T':L,'I2':D2,'I3':D3,'Tdisjoint':U};vals={}
for k,d in dset.items():
 vals[k]=[m.evaluate(C,qq,d,F1) for qq in Q]
for k0,k in [('F','F'),('A','A'),('T','T'),('I3','I')]:
 for field in ['gamma','alpha','beta','fraction']:close(vals[k0][ref][field],old12[k+'_'+field].to_numpy())
assert np.array_equal(cmeta.cell,old12.cell);print('FD2/12 replay passed',len(cmeta),flush=True)
# FD23 adds geometry and density scenarios to the exact FD16 setup above.
from scipy.special import softmax
EXTRA={'bat_vertical_fd_FD3.zip':'00bb1bb99f309d3e8424c959ef2d6ed706ed7b4be7743b1d3d8558f54c1d9e96','v83-environment.zip':'843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7'}
for name,h in EXTRA.items():
 p=DATA/name;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==h;Z[name]=zipfile.ZipFile(p);assert Z[name].testzip() is None
EXTRA['bat_vertical_fd_FD16.zip']='89d4e9d586f9d2fed65590ac72029306a48802447031d240957b9233f9f63cad'
p=DATA/'bat_vertical_fd_FD16.zip';assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==EXTRA['bat_vertical_fd_FD16.zip'];Z[p.name]=zipfile.ZipFile(p);assert Z[p.name].testzip() is None
old16=csv(Z[p.name],'results/cells.csv').query('admitted==True').reset_index(drop=True);ck(np.array_equal(cmeta.cell,old16.cell))
for k in ['F','A','T','I3']:
 for v in ['gamma','beta','fraction']:close(vals[k][ref][v],old16[k+'_'+v].to_numpy())
PINS.update(EXTRA);z3=Z['bat_vertical_fd_FD3.zip'];z83=Z['v83-environment.zip'];manifest_checks=0
for key in ['bat_vertical_fd_FD2.zip','bat_vertical_fd_FD3.zip','bat_vertical_fd_FD12.zip','bat_vertical_fd_FD16.zip']:
 z=Z[key];ma=js(z,'fd3/manifest.json' if key=='bat_vertical_fd_FD3.zip' else 'manifest.json');entries=ma.get('files',ma)
 if isinstance(entries,dict):entries=[{'path':k,'sha256':v if isinstance(v,str) else v.get('sha256')} for k,v in entries.items() if isinstance(v,(str,dict))]
 for ent in entries:
  if ent.get('sha256'):assert hashlib.sha256(z.read(ent['path'])).hexdigest()==ent['sha256'];manifest_checks+=1
b=z83.read('native_environment_cache.npz');assert hashlib.sha256(b).hexdigest()=='6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf';env=np.load(io.BytesIO(b))
for k in ['row','col','region','regions']:ck(np.array_equal(env[k],e[k]))
H=np.expm1(env['values'][:,0]);assert len(H)==167361 and 6<H.min()<6.1 and 78<H.max()<79
R=np.arange(17)/16;AE=np.arange(17)*5.;T=m.T
def ov(src,dst):return np.maximum(0,np.minimum(src[...,1:,None],dst[...,None,1:])-np.maximum(src[...,:-1,None],dst[...,None,:-1]))/np.diff(src,axis=-1)[..., :,None]
def geom(h):return ov(h[:,None]*R,AE)
Denv=np.empty((len(H),16))
for j in range(0,len(H),4096):
 sl=slice(j,j+4096);B=geom(H[sl]);close(B.sum(-1),np.ones(B.shape[:2]));Denv[sl]=np.einsum('nra,na->nr',B,e['mean_PAVD'][sl])/.1
rec3=js(z3,'fd3/results/receipt.json');close(Denv.mean(0),rec3['density_mean']);par=rec3['model_parameters']['P4'];v=np.array(par['parameters']);ix={s:i for i,s in enumerate(tree['names'])};ii=[ix[s] for s in par['train']];jj=[ix[s] for s in names];K=tree['cov'][np.ix_(ii,ii)];zp=(np.log(tr.loc[names,m.COLS].to_numpy())-par['mu'])/par['sd'];s4=np.column_stack([np.ones(len(names)),tree['cov'][np.ix_(jj,ii)]@np.linalg.inv(K),zp])@v[:-2];d4=v[-2]+v[-1]*zp[:,0];qflat=softmax(s4[:,None]*T,axis=1)
ra=r['transform'];er=e['transform'];xx=er[2]+(e['col']+.5)*er[0];yy=er[5]+(e['row']+.5)*er[4];keys=np.floor((yy-ra[5])/ra[4]).astype(int)*r['shape'][1]+np.floor((xx-ra[2])/ra[0]).astype(int);order=np.argsort(keys,kind='stable');un,st,ct=np.unique(keys[order],return_index=True,return_counts=True);groups={k:order[a:a+n] for k,a,n in zip(un,st,ct)}
old3=csv(z3,'fd3/results/cells.csv');ck(np.array_equal(old3.cell,meta.cell))
def calc(J,D):
 p=J.sum(-1);w=J.sum(-2);ck(abs(p.sum(-1)-1)<1e-10);ck(J>=-1e-12)
 gamma=np.stack([((p@dd)*p).sum(-1) for dd in D],1);v=np.divide(J,np.sqrt(w[:,None,:]),out=np.zeros_like(J),where=w[:,None,:]>0);alpha=np.stack([((dd@v)*v).sum((1,2)) for dd in D],1);beta=gamma-alpha;ck(beta>=-1e-10);beta=np.maximum(beta,0);f=np.divide(beta,gamma,out=np.full_like(beta,np.nan),where=gamma>1e-12);return np.stack([gamma,alpha,beta,f],-1)
def joint(q,w=None):return q/q.shape[-2] if w is None else q*w[...,None]/w.sum(-1)[...,None,None]
rng=np.random.default_rng(20261204);fullsample=rng.choice(np.flatnonzero(meta.n_species>=5),40,replace=False)
for i in fullsample:
 ids=np.flatnonzero(M[i]);g=groups[meta.cell.iloc[i]];B=geom(H[g]);loc=softmax(s4[ids][None,:,None]*T+d4[ids][None,:,None]*Denv[g,None,:],axis=2);dd=Dfull[np.ix_(ids,ids)][None,:,:]
 for k,qr,qa in [('P4local',loc.mean(0),(loc@B).mean(0)),('P4flat',qflat[ids],qflat[ids]@B.mean(0)),('P3three',q[ref,ids],q[ref,ids]@B.mean(0))]:
  expected=np.array([[old3.loc[i,f'{k}_{h}_{z}'] for z in ['gamma','alpha','beta','fraction']] for h in ['rel','abs']]);close(calc(joint(np.stack([qr,qa])),dd)[:,0],expected)
print('FD3 sample replay passed',flush=True)
DD=np.stack([DF,DA,L,D3]);domains=['F','A','T','I3'];conditions=['baseline']+[f'{k}{c}' for c in [75,50] for k in ['A','B','B_eq','C']]+['Q50','Q100'];N=len(C);G=np.empty((N,len(sc),len(conditions),2,4,4));ret=np.ones((N,len(sc),len(conditions)));Dnames=['P4local','D50','D100','P4flat'];GD=np.empty((N,4,2,4,4));Hmean=np.zeros(N);sample=set(rng.choice(N,40,replace=False));direct=0
trans={h:ov(np.linspace(0,h,int(16*h)+1),h*R) for h in [.75,.5]}
for h,b in trans.items():close(b.sum(1),np.ones(int(16*h)))
for i,mask in enumerate(C):
 ids=np.flatnonzero(mask);ix=np.flatnonzero(common)[ids];g=groups[cmeta.cell.iloc[i]];hh=H[g];Hmean[i]=hh.mean();assert len(g)==cmeta.native_cells.iloc[i];B=geom(hh);bm=B.mean(0);d=DD[:,ids][:,:,ids];u=Q[:,ids];ns=len(ids);jr=[joint(u)];ja=[joint(u@bm)]
 for h in [.75,.5]:
  k=int(16*h);bn=geom(h*hh);ck(abs(bn.sum(-1)-1)<1e-12);bavg=bn.mean(0);cut=u[:,:,:k]@trans[h];rho=cut.sum(-1);close(rho,u[:,:,:k].sum(-1));bq=cut/rho[:,:,None];cq=cut+(1-rho[:,:,None])/16
  rj=[joint(u),joint(bq,rho),joint(bq),joint(cq)];jr+=rj
  # Integrate original truncated bins directly into 5 m grid, not via the new relative bins.
  original_cut=ov(hh[:,None]*R[:k+1],AE);ck(abs(original_cut.sum(-1)-1)<1e-12);cutabs=u[:,:,:k]@original_cut.mean(0);close(cutabs.sum(-1),rho);aq=cutabs/rho[:,:,None];ca=cutabs+(1-rho[:,:,None])*(np.ones(16)/16@bavg)[None,None,:];ja += [joint(u@bavg),joint(aq,rho),joint(aq),joint(ca)]
  for label in ['B','B_eq']:ret[i,:,conditions.index(f'{label}{int(100*h)}')]=rho.mean(1)
 for h in [.5,1.]:
  z=(1-h)*u+h*u.mean(1,keepdims=True);jr.append(joint(z));ja.append(joint(z@bm))
 J=np.stack([np.stack(jr,1),np.stack(ja,1)],2);G[i]=calc(J.reshape(-1,ns,16),d).reshape(len(sc),len(conditions),2,4,4)
 for h in [75,50]:
  close(G[i,:,conditions.index(f'A{h}'),0],G[i,:,0,0]);ck(G[i,:,conditions.index(f'C{h}'),0,:,2]<=G[i,:,0,0,:,2]+1e-10)
 for h,k in [(.5,'Q50'),(1.,'Q100')]:close(G[i,:,conditions.index(k),:,:,2],(1-h)**2*G[i,:,0,:,:,2])
 ck(G[i,sc.index('P0_reference'),:,:,:,2]<1e-10)
 for j,k in enumerate(conditions):
  if k in ['B75','B50']:continue
  close(G[i,:,j,:,:,0],np.broadcast_to(G[i,:,0,0,:,0][:,None,:],G[i,:,j,:,:,0].shape))
 ds=[];das=[];den=Denv[g];dm=den.mean(1,keepdims=True)
 for h in [0,.5,1]:
  x=(1-h)*den+h*dm;close(x.mean(1),dm[:,0]);loc=softmax(s4[ix][None,:,None]*T+d4[ix][None,:,None]*x[:,None,:],axis=2);ds.append(loc.mean(0));das.append((loc@B).mean(0))
 ds.append(qflat[ix]);das.append(qflat[ix]@bm);GD[i]=calc(joint(np.stack([ds,das],axis=1).reshape(-1,ns,16)),d).reshape(4,2,4,4);close(GD[i,2],GD[i,3])
 if i in sample:
  for j,k in enumerate(conditions):
   v=J[ref,j,0];scale=1 if k in ['baseline','Q50','Q100'] else int(k[-2:])/100
   if k.startswith(('B','C')):
    kk=int(scale*16);orig=u[ref,:,:kk];rr=orig.sum(1);a0=np.array([sum(np.diff(np.interp(AE,h*R[:kk+1],np.r_[0,np.cumsum(oo)])) for h in hh)/len(hh) for oo in orig]);
    if k.startswith('B_eq'):expected=a0/rr[:,None]/ns
    elif k.startswith('B'):expected=a0/rr.sum()
    else:
     uniform=np.mean([np.diff(np.clip(AE/(scale*h),0,1)) for h in hh],axis=0);expected=(a0+(1-rr[:,None])*uniform)/ns
   else:expected=np.array([sum(np.diff(np.interp(AE,np.linspace(0,scale*h,17),np.r_[0,np.cumsum(vv)])) for h in hh)/len(hh) for vv in v])
   close(expected,J[ref,j,1]);direct+=expected.size
   for h,jj in enumerate(J[ref,j]):
    pp=jj.sum(1);w=jj.sum(0)
    for t,dd in enumerate(d):
     ga=sum(pp[a]*pp[b]*dd[a,b] for a in range(ns) for b in range(ns));al=sum(float(jj[:,k]@dd@jj[:,k]/w[k]) for k in range(16) if w[k]>0);close(np.array([ga,al,ga-al]),G[i,ref,j,h,t,:3]);direct+=3
 if i%500==0:print('cell',i,flush=True)
for k,k12 in enumerate(['F','A','T','I']):
 for j,z in enumerate(['gamma','alpha','beta','fraction']):close(G[:,ref,0,0,k,j],old12[k12+'_'+z].to_numpy())
np.savez(O/'scenario_metrics.npz',cell=cmeta.cell.to_numpy(),species=cn,scenarios=np.array(sc),conditions=np.array(conditions),coordinate=np.array(['relative','absolute']),domains=np.array(domains),metrics=np.array(['gamma','alpha','beta','fraction']),G=G,retained_mass=ret,density_conditions=np.array(Dnames),GD=GD)
print('all scenarios computed',flush=True)
receipt=dict(status='COMPLETE_CONDITIONAL_STRUCTURE_SCENARIOS_NO_CALIBRATION',protocol='ddc9815934f77bb13ccaa81b8f4fe564e3b1c533',source_pins={**PINS,**m.HASHES},species=len(cn),active_species=int(C.any(0).sum()),cells=N,native_input_cells=len(H),native_in_admitted_cells=int(cmeta.native_cells.sum()),manifest_checks=manifest_checks,numeric_checks=checks,independent_direct_scalar_checks=direct,max_numeric_error=err,full_FD3_replay_cells=len(fullsample),P4_held_scores=rec3['held_study_mean'],limitations=['Fixed prior q and range membership; no new fit or actual disturbance forecast.','RH98 proxy; equal native cells within coarse cell.','Top loss removes modeled probability mass, not actual abundance.','P4 density model failed prior held-study test.','All metrics conditional, not confidence intervals.'])
(O/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k!='source_pins'},indent=2),flush=True)
