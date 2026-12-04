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
# FD24: exact FD16 input replay above, annual source geometry below.
EXTRA={'fd24-annual-gedi-native.zip':'a5593b9822e4796120838f78cfec29523db5a1cf17bb934418fa30bbbacfa608','bat_vertical_fd_FD16.zip':'89d4e9d586f9d2fed65590ac72029306a48802447031d240957b9233f9f63cad'}
for name,h in EXTRA.items():
 p=DATA/name;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==h;Z[name]=zipfile.ZipFile(p);assert Z[name].testzip() is None
PINS.update(EXTRA);z24=Z['fd24-annual-gedi-native.zip'];rec=js(z24,'receipt.json');assert rec['status']=='ANNUAL_NATIVE_READY' and rec['native_sha256']=='fca615b895a55730671029604a1beca16fc4a5f5795da6842412522559d92b44'
b=z24.read('annual_native.npz');assert hashlib.sha256(b).hexdigest()==rec['native_sha256'];a24=np.load(io.BytesIO(b),allow_pickle=False)
for k in ['row','col','region','regions','shape','transform','epsg']:ck(np.array_equal(a24[k],e[k]))
ck(hashlib.sha256(np.c_[a24['row'],a24['col'],a24['region']].astype('<i4').tobytes()).hexdigest()=='863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f')
old16=csv(Z['bat_vertical_fd_FD16.zip'],'results/cells.csv').query('admitted==True').reset_index(drop=True);ck(np.array_equal(cmeta.cell,old16.cell))
for k in ['F','A','T','I3']:
 for v in ['gamma','beta','fraction']:close(vals[k][ref][v],old16[k+'_'+v].to_numpy())
ra=r['transform'];er=e['transform'];xx=er[2]+(e['col']+.5)*er[0];yy=er[5]+(e['row']+.5)*er[4];keys=np.floor((yy-ra[5])/ra[4]).astype(int)*r['shape'][1]+np.floor((xx-ra[2])/ra[0]).astype(int);order=np.argsort(keys,kind='stable');un,st,ct=np.unique(keys[order],return_index=True,return_counts=True);groups={int(k):order[a:a+n] for k,a,n in zip(un,st,ct)}
orig=np.isin(keys,cmeta.cell);assert orig.sum()==134003
for i,c in cmeta.iterrows():assert len(groups[c.cell])==c.native_cells
mean={y:a24[f'mean_{y}'] for y in (2020,2021,2022)};med={y:a24[f'median_{y}'] for y in mean};se={y:a24[f'se_{y}'] for y in mean};count={y:a24[f'count_{y}'] for y in mean}
for y in mean:
 v=count[y][np.isfinite(count[y])];ck((v>=0)&(abs(v-np.rint(v))<1e-5))
def valid(y,h,ct,base=False):return np.isfinite(h[y])&(h[y]>0)&(h[y]<=80)&np.isfinite(se[y])&(se[y]>=0)&np.isfinite(count[y])&(count[y]>=ct)&((h[y]>=5) if base else True)
settings=[('primary',100,.5,'mean','raw',False),('count10',10,.5,'mean','raw',False),('count50',50,.5,'mean','raw',False),('count500',500,.5,'mean','raw',False),('coverage75',100,.75,'mean','raw',False),('median',100,.5,'median','raw',False),('screen2m',100,.5,'mean','2m',False),('screenSE',100,.5,'mean','SE',False),('all3years',100,.5,'mean','raw',True),('no_count_threshold',0,.5,'mean','raw',False)]
R=np.arange(17)/16;AE=np.arange(17)*5.;DD=np.stack([DF,DA,L,D3]);domains=['F','A','T','I3'];conditions=['baseline20','A22','B22','B_eq22','C22'];metrics=['gamma','alpha','beta','fraction']
def overlap(src,dst):return np.maximum(0,np.minimum(src[...,1:,None],dst[...,None,1:])-np.maximum(src[...,:-1,None],dst[...,None,:-1]))/np.diff(src,axis=-1)[..., :,None]
def matrices(h0,h1,relative=False):
 src0=h0[:,None]*R;src1=h1[:,None]*R;dst=src1 if relative else AE
 B0=np.broadcast_to(np.eye(16),(len(h0),16,16)) if relative else overlap(src0,AE)
 A=np.broadcast_to(np.eye(16),(len(h0),16,16)) if relative else overlap(src1,AE)
 upper=np.minimum(np.minimum(src0[:,1:,None],dst[...,None,1:]),h1[:,None,None]);lower=np.maximum(src0[:,:-1,None],dst[...,None,:-1]);cut=np.maximum(0,upper-lower)/np.diff(src0,axis=-1)[..., :,None]
 B=np.where((h1<h0)[:,None,None],cut,A);remain=B.sum(-1);unif=np.diff(np.clip((dst if relative else AE[None,:])/h1[:,None],0,1),axis=-1);Cmat=B+(1-remain)[...,None]*unif[:,None,:]
 close(B0.sum(-1),np.ones((len(h0),16)));close(A.sum(-1),np.ones((len(h0),16)));close(Cmat.sum(-1),np.ones((len(h0),16)));ck((remain>=-1e-12)&(remain<=1+1e-12));ck(B>=0)
 return np.stack([B0.mean(0),A.mean(0),B.mean(0),Cmat.mean(0)])
def calc(J,D):
 p=J.sum(-1);w=J.sum(-2);ck(abs(p.sum(-1)-1)<1e-10);ck(J>=-1e-12)
 gamma=np.stack([((p@dd)*p).sum(-1) for dd in D],1);v=np.divide(J,np.sqrt(w[:,None,:]),out=np.zeros_like(J),where=w[:,None,:]>0);alpha=np.stack([((dd@v)*v).sum((1,2)) for dd in D],1);beta=gamma-alpha;ck(beta>=-1e-10);beta=np.maximum(beta,0);f=np.divide(beta,gamma,out=np.full_like(beta,np.nan),where=gamma>1e-12);return np.stack([gamma,alpha,beta,f],-1)
def calc_cell(u,d,mat):
 j0=u@mat[0];ja=u@mat[1];jb=u@mat[2];jc=u@mat[3];rho=jb.sum(-1);ns=u.shape[1];ck(rho>0)
 J=np.stack([j0/ns,ja/ns,jb/rho.sum(1)[:,None,None],jb/rho[:,:,None]/ns,jc/ns],axis=1);out=calc(J.reshape(-1,ns,16),d).reshape(len(u),5,4,4)
 for k in [1,3,4]:close(out[:,k,:,0],out[:,0,:,0])
 return out,rho.mean(1),J
rng=np.random.default_rng(20261204);direct=0
# Optional integer setting index enables bounded checkpoint runs. All settings use all 8 fixed profiles.
selected=list(range(len(settings))) if len(sys.argv)<3 else [int(x) for x in sys.argv[2].split(",")]
for ixset in selected:
 label,ct,cov,typ,screen,three=settings[ixset];h=mean if typ=='mean' else med
 mask=valid(2020,h,ct,True)&valid(2022,h,ct)&orig
 if three:mask &= valid(2021,h,ct)
 ids_keep=[];ns0=[]
 for i,(cell,n0) in enumerate(zip(cmeta.cell,cmeta.native_cells)):
  g=groups[cell];ng=g[mask[g]]
  if len(ng)>=5 and len(ng)/n0>=cov:ids_keep.append(i);ns0.append(ng)
 ix=np.array(ids_keep,int);n=len(ix);cf=cmeta.iloc[ix].copy().reset_index(drop=True);G=np.empty((n,len(sc),5,2,4,4));ret=np.empty((n,len(sc)));geomstats=[]
 sample=set(rng.choice(n,min(n,24),replace=False)) if label=='primary' else set();check0=checks;direct0=direct
 for j,(i,g) in enumerate(zip(ix,ns0)):
  h0=h[2020][g];h1=h[2022][g].copy();raw=h1.copy();delta=h1-h0
  if screen=='2m':h1[abs(delta)<2]=h0[abs(delta)<2]
  if screen=='SE':
   w=abs(delta)<=2*np.sqrt(se[2020][g]**2+se[2022][g]**2);h1[w]=h0[w]
  ids=np.flatnonzero(C[i]);u=Q[:,ids];d=DD[:,ids][:,:,ids]
  for k,relative in enumerate([True,False]):
   mat=matrices(h0,h1,relative);out,ret0,J=calc_cell(u,d,mat);G[j,:,:,k]=out
   if k==0:ret[j]=ret0;close(out[:,0],out[:,1]);close(out[ref,0],np.array([[vals[domain][ref][v][i] for v in metrics] for domain in domains]))
   else:close(ret[j],ret0)
   ck(out[sc.index('P0_reference'),:,:,2]<1e-10)
   if j in sample and not relative:
    zz=[]
    for vv in u[ref]:
     b0=[];aa=[];bb=[];cc=[]
     for x,y in zip(h0,h1):
      cum=np.r_[0,np.cumsum(vv)];v0=np.diff(np.interp(AE,x*R,cum));va=np.diff(np.interp(AE,y*R,cum));vb=np.diff(np.interp(np.minimum(AE,y),x*R,cum)) if y<x else va;vc=vb+(1-vb.sum())*np.diff(np.clip(AE/y,0,1));b0.append(v0);aa.append(va);bb.append(vb);cc.append(vc)
     zz.append(np.stack([np.mean(b0,0),np.mean(aa,0),np.mean(bb,0),np.mean(cc,0)]))
    a0=np.array(zz).transpose(1,0,2);rr=a0[2].sum(1);ns=len(ids);J2=np.stack([a0[0]/ns,a0[1]/ns,a0[2]/rr.sum(),a0[2]/rr[:,None]/ns,a0[3]/ns]);close(J2,J[ref]);direct+=J2.size
    for k0,joint in enumerate(J2):
     pp=joint.sum(1);ww=joint.sum(0)
     for t,dd in enumerate(d):
      ga=sum(pp[a]*pp[b]*dd[a,b] for a in range(ns) for b in range(ns));al=sum(float(joint[:,k]@dd@joint[:,k]/ww[k]) for k in range(16) if ww[k]>0);close([ga,al,ga-al],out[ref,k0,t,:3]);direct+=3
  good21=valid(2021,h,ct)[g];hg=h[2021][g][good21];d01=hg-h0[good21];d12=raw[good21]-hg
  geomstats.append(dict(paired_native=len(g),native_coverage=len(g)/cf.native_cells.iloc[j],H20=float(h0.mean()),H22=float(raw.mean()),H22_scenario=float(h1.mean()),delta=float((raw-h0).mean()),scenario_delta=float((h1-h0).mean()),native_decline=float((raw<h0).mean()),native_abs_ge2=float((abs(raw-h0)>=2).mean()),native_screened_fraction=float((h1!=raw).mean()),matched21=int(good21.sum()),H21=float(hg.mean()) if len(hg) else np.nan,three_year_monotone=float((((d01>=0)&(d12>=0))|((d01<=0)&(d12<=0))).mean()) if len(hg) else np.nan,shot_ratio=float((count[2022][g]/np.maximum(count[2020][g],1)).mean()),count20=float(count[2020][g].mean()),count22=float(count[2022][g].mean()),se20=float(se[2020][g].mean()),se22=float(se[2022][g].mean()),mean_median_delta_disagree=float((np.sign(mean[2022][g]-mean[2020][g])!=np.sign(med[2022][g]-med[2020][g])).mean())))
 cf=pd.concat([cf,pd.DataFrame(geomstats)],axis=1);cf['setting']=label;cf['retained_mass']=ret[:,ref]
 sup=dict(setting=label,matched_native_all=int(mask.sum()),coarse_cells=n,native_used=int(cf.paired_native.sum()),H20=float(cf.H20.mean()),H22=float(cf.H22.mean()),delta=float(cf.delta.mean()),native_decline=float(cf.native_decline.mean()),paired_native21=int(cf.matched21.sum()),three_year_monotone=float(cf.three_year_monotone.mean()),screened_fraction=float(cf.native_screened_fraction.mean()),median_mean_sign_disagree=float(cf.mean_median_delta_disagree.mean()),coverage=float(cf.native_coverage.mean()),numeric_checks=checks-check0,direct_checks=direct-direct0,max_error=err)
 print('setting',label,'support',sup, 'I3', G[:,ref,:,1,3,3].mean(0),flush=True)
 np.savez_compressed(O/f'metrics_{label}.npz',cell=cf.cell.to_numpy(),species=cn,scenarios=np.array(sc),conditions=np.array(conditions),coordinate=np.array(['relative','absolute']),domains=np.array(domains),metrics=np.array(metrics),G=G,retained_mass=ret)
 for k,kname in enumerate(conditions):
  for d,domain in enumerate(domains):
   for m0,mname in enumerate(metrics):cf[f'{kname}_{domain}_{mname}']=G[:,ref,k,1,d,m0]
 cf.to_csv(O/f'cells_{label}.csv',index=False);(O/f'support_{label}.json').write_text(json.dumps(sup,indent=2,allow_nan=False))
 if label=='primary':
  receipt=dict(status='PRIMARY_CALCULATION_COMPLETE',protocol='9a96a75ed124b53462bd598af2c61842b91ca7c0',source_correction='55fc88a54e6b5670f47b4f0c02eb9290dc220ea5',source_run=47282938783,artifact=15816194824,source_receipt=rec,source_pins={**PINS,**m.HASHES},input_checks=check0,primary_active_species=int(C[ix].any(0).sum()),limitations=['Annual footprint aggregates, not paired tree heights.','Fixed species ranges and q; no ecological calibration.','Loss/redistribution counterfactual assumptions.','SE screen heuristic.'])
  (O/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
print('DONE',checks,direct,err,flush=True)
