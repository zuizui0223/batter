"""FD2: reconstruct relative-height P2/P3 scenarios from pinned sources.
All geographic outputs are range-weighted conditional scenarios, not actual bat occupancy.
Run: OPENBLAS_NUM_THREADS=1 python run.py --inputs /mnt/data --out results
"""
import argparse, hashlib, io, json, zipfile, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import softmax, logsumexp
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from pyproj import Transformer
import rasterio
from rasterio.transform import Affine

HASHES={
'b9-native-range-support.zip':'2840ee598d8436baa010829bf639498928d01675d2925daf72fbeb2a0a8be60e',
'v95b-absolute-height-profile-cube.zip':'c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3',
'crane-physical-lsa-crosswalk.zip':'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09',
'b8-pinned-phylacine.zip':'a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b'}
COLS=['AR','WL_N_m2','mass_g_physical']
SITE={'Bernard':(33.5,30,37,(0,2.5),(17,30),2323,1075),'Ingle':(25,20,30,(0,3),(3,16),27,87.5),'Mocoa':(26.1396, max(20,26.1396*.8),max(20,26.1396)*1.2,(0,3),(10,20),648,648)}
SCENARIOS=['reference','detect_0.5','detect_2','mass_operator','low_H','high_H']
T=2*(np.arange(16)+.5)/16-1

def sha(x): return hashlib.sha256(x).hexdigest()
def loadnp(z,n):
    with np.load(io.BytesIO(z.read(n)),allow_pickle=False) as a: return {k:a[k] for k in a.files}
def load_inputs(root):
    zs={}
    for n,h in HASHES.items():
        p=root/n; assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==h,n
        z=zipfile.ZipFile(p); assert z.testzip() is None; zs[n]=z
    tr=zs['crane-physical-lsa-crosswalk.zip']; b=tr.read('primary_LSA_physical.csv'); assert sha(b)=='99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b'
    traits=pd.read_csv(io.BytesIO(b)); traits['species']=traits['scientificName.iucn'].str.lower().str.replace(' ','_'); traits=traits.set_index('species'); assert len(traits)==280 and traits.index.is_unique
    z=zs['b9-native-range-support.zip']; assert sha(z.read('source_ranges.npz'))=='71c9b92f4058dd4fb89486d57bb7c5d4a109ceff267898ed3ff637dce6f2b0f8'; ranges=loadnp(z,'source_ranges.npz')
    z=zs['v95b-absolute-height-profile-cube.zip']; assert sha(z.read('gedi_absolute_profiles.npz'))=='1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77'; env=loadnp(z,'gedi_absolute_profiles.npz')
    z=zs['b8-pinned-phylacine.zip']; assert sha(z.read('phylogeny.npz'))=='cb237a6d4d097b4b47c4ec376feb342ee519228f3b3821311952899f010a1753'; tree=loadnp(z,'phylogeny.npz')
    for z in zs.values(): z.close()
    assert int(ranges['epsg'])==int(env['epsg'])==6933 and env['complete'].all() and len(env['row'])==167361
    assert np.allclose(tree['cov'],tree['cov'].T) and np.linalg.eigvalsh(tree['cov']).min()>0
    b=Path(__file__).with_name('b3_subset.json').read_bytes(); assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='0b3be77340e5ca91868d505a9f1c4f4c0536882a'
    subset=json.loads(b); st=pd.DataFrame(subset['traits'],columns=['species',*COLS,'guild']).set_index('species'); assert np.allclose(st[COLS],traits.loc[st.index,COLS],rtol=0,atol=1e-12)
    obs=pd.DataFrame(subset['obs'],columns=['site','species','low','high']); assert len(obs)==15 and obs.species.nunique()==12
    return traits,ranges,env,tree,obs

def operator(site,scenario):
    H,lo,hi,low,high,effl,effh=SITE[site]; H=lo if scenario=='low_H' else hi if scenario=='high_H' else H
    e=np.linspace(0,H,17); bw=H/16
    def kern(r):
        overlap=np.maximum(0,np.minimum(e[1:],r[1])-np.maximum(e[:-1],r[0]))/bw
        return overlap if scenario=='mass_operator' else overlap/(r[1]-r[0])
    if scenario=='detect_0.5':effh*=.5
    if scenario=='detect_2':effh*=2
    return np.stack([effl*kern(low),effh*kern(high)])

def fit(obs,traits,tree,model,scenario,predict_names):
    train=sorted(obs.species.unique()); nt=len(train); ix={s:i for i,s in enumerate(tree['names'])}; a=[ix[s] for s in train]; c=[ix[s] for s in predict_names]; K=tree['cov'][np.ix_(a,a)]; Kinv=np.linalg.inv(K)
    xt=np.log(traits.loc[train,COLS].to_numpy()); mean=xt.mean(0); sd=xt.std(0);sd=np.where(sd>1e-8,sd,1); z=(xt-mean)/sd; zp=(np.log(traits.loc[predict_names,COLS].to_numpy())-mean)/sd
    # Design of slopes, with BM random effects and optionally fixed morphology terms.
    X=np.ones((nt,1)) if model=='P1' else np.column_stack([np.ones(nt),np.eye(nt),z]) if model=='P3' else np.column_stack([np.ones(nt),np.eye(nt)])
    if model=='P0':return np.full((len(predict_names),16),1/16),0.,0.,{}
    xp=np.ones((len(c),1)) if model=='P1' else np.column_stack([np.ones(len(c)),tree['cov'][np.ix_(c,a)]@Kinv,zp]) if model=='P3' else np.column_stack([np.ones(len(c)),tree['cov'][np.ix_(c,a)]@Kinv])
    R=np.eye(X.shape[1]);
    if model!='P1':R[1:1+nt,1:1+nt]=Kinv
    idx=np.array([train.index(s) for s in obs.species]); xo=X[idx]; y=(obs.high/(obs.high+obs.low)).to_numpy(); ops=np.stack([operator(s,scenario) for s in obs.site]); counts=obs.site.value_counts(); w=np.array([1/len(counts)/counts[s] for s in obs.site]);
    def loss(b):
        eta=(xo@b)[:,None]*T; q=softmax(eta,axis=1); m=(ops*q[:,None,:]).sum(axis=2); p=m[:,1]/m.sum(axis=1); p=np.clip(p,1e-15,1-1e-15)
        nll=-(y*np.log(p)+(1-y)*np.log1p(-p)); means=(ops*q[:,None,:]*T).sum(axis=2)/m; grad=xo.T@(w*(p-y)*(means[:,1]-means[:,0]))+.05*R@b
        return float(w@nll+.025*b@R@b),grad
    res=minimize(loss,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1e-10,'maxiter':2000}); v,g=loss(res.x);assert np.max(np.abs(g))<1e-7,(model,scenario,res.message,np.max(np.abs(g)))
    return softmax((xp@res.x)[:,None]*T,axis=1),float(v),float(np.max(np.abs(g))),{'train':train,'parameters':res.x.tolist(),'mean':mean.tolist(),'sd':sd.tolist()}

def heldscore(obs,q,scenario):
    op=np.stack([operator(s,scenario) for s in obs.site]);m=(op*q[:,None,:]).sum(axis=2);p=m[:,1]/m.sum(1);y=(obs.high/(obs.high+obs.low)).to_numpy();return float(np.mean(-y*np.log(p)-(1-y)*np.log1p(-p)))

def membership(r,e,traits,tree):
    raw=np.unpackbits(r['packed'],axis=1,count=int(np.prod(r['shape'])),bitorder='big').astype(bool)
    # Validate bit order against the exact range support file aggregate; per-species counts invariant to bit order.
    # Source builder uses np.packbits default (big); check the published geographic-support counts as a separate test below.
    assert raw.sum()==170745
    rnames=list(r['names']); names=sorted(set(rnames)&set(traits.index)&set(tree['names']));idx=[rnames.index(s) for s in names]
    aff=r['transform']; er=e['transform']; x=er[2]+(e['col']+.5)*er[0];y=er[5]+(e['row']+.5)*er[4];rr=np.floor((y-aff[5])/aff[4]).astype(int);cc=np.floor((x-aff[2])/aff[0]).astype(int)
    assert ((rr>=0)&(rr<r['shape'][0])&(cc>=0)&(cc<r['shape'][1])).all()
    ids=rr*r['shape'][1]+cc; cells,inv,cnt=np.unique(ids,return_inverse=True,return_counts=True); region=np.zeros((len(cells),len(e['regions'])),int);np.add.at(region,(inv,e['region']),1)
    envmean={}
    for key in ['integrated_density_index','foliage_center_m','effective_bins']:
        v=e[key];assert np.isfinite(v).all();envmean[key]=np.bincount(inv,weights=v)/cnt
    # all 274 original roster: known B9 output exact center support, prior to strict subset selection
    full=raw[:,cells];print('B9 geographic replay',int(full.any(axis=1).sum()),len(cells),int(full.any(axis=0).sum()),int(full.sum()),int((full*cnt).sum()),flush=True)
    assert (int(full.any(axis=1).sum()),len(cells),int(full.sum()),int((full*cnt).sum()))==(255,5469,98753,3474355),'B9 support replay mismatch'
    M=raw[np.ix_(idx,cells)].T;active=M.any(axis=0);M=M[:,active]; names=np.array(names)[active]; support=M.any(axis=1);cells=cells[support];cnt=cnt[support];region=region[support];M=M[support];envmean={k:v[support] for k,v in envmean.items()}
    assert (region.sum(1)==cnt).all(); rr,cc=np.divmod(cells,r['shape'][1]); xx=aff[2]+(cc+.5)*aff[0]; yy=aff[5]+(rr+.5)*aff[4];lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(xx,yy)
    meta=pd.DataFrame({'cell':cells,'row':rr,'col':cc,'lon':lon,'lat':lat,'region':e['regions'][region.argmax(1)],'native_cells':cnt,'n_species':M.sum(1),**envmean});return names,M,meta

def evaluate(M,q,D,z):
    n=M.sum(1);a=M/n[:,None]; gamma=np.sum((a@D)*a,axis=1); w=a@q; alpha=np.zeros(len(M)); layers=[]; cwm=[]; eff=[]
    for h in range(q.shape[1]):
        p=a*q[:,h]/w[:,h,None];Q=np.sum((p@D)*p,axis=1);alpha+=w[:,h]*Q;layers.append(Q);cwm.append(p@z);eff.append(1/(p*p).sum(1))
    beta=gamma-alpha;assert beta.min()>-1e-10 and np.max(np.abs(w.sum(1)-1))<1e-12
    beta=np.maximum(beta,0);frac=np.divide(beta,gamma,out=np.full_like(beta,np.nan),where=gamma>1e-12)
    return dict(gamma=gamma,alpha=alpha,beta=beta,fraction=frac,layer=np.stack(layers,axis=1),cwm=np.stack(cwm,axis=1),effective=np.stack(eff,axis=1),mass=w)

def run(root,out):
    out.mkdir(parents=True,exist_ok=True); traits,r,e,tree,obs=load_inputs(root)
    names,M,meta=membership(r,e,traits,tree);X=np.log(traits[COLS].to_numpy()); z=(np.log(traits.loc[names,COLS].to_numpy())-X.mean(0))/X.std(0);D=cdist(z,z)
    # Freeze reference support and parameters before generating geographic summaries.
    score=[];qdata={};params={}
    for model in ['P0','P1','P2','P3']:
        for site in sorted(obs.site.unique()):
            train=obs[obs.site!=site];test=obs[obs.site==site];q,_,grad,_=fit(train,traits,tree,model,'reference',list(test.species));score.append({'model':model,'site':site,'loss':heldscore(test,q,'reference'),'max_grad':grad})
    scores=pd.DataFrame(score);scores.to_csv(out/'held_study_replay.csv',index=False);print(scores.groupby('model').loss.mean(),flush=True)
    expected={'P0':.5436180824,'P1':.5655797743,'P2':.5671119094,'P3':.5255721865};replay={k:float(scores[scores.model==k].loss.mean()-v) for k,v in expected.items()};print('replay error',replay,flush=True)
    assert max(abs(v) for v in replay.values())<2e-5,'B3 reference score did not reproduce'
    for model in ['P0','P2','P3']:
        for sc in SCENARIOS if model=='P3' else ['reference']:
            q,obj,grad,p=fit(obs,traits,tree,model,sc,list(names)); k=model+'_'+sc;qdata[k]=q;params[k]={'objective':obj,'max_grad':grad,**p}
    # geography, fixed primary trait roster scaling
    summary=meta.copy();results={}
    for k,q in qdata.items():
        res=evaluate(M,q,D,z);results[k]=res
        for col in ['gamma','alpha','beta','fraction']:summary[f'{k}_{col}']=res[col]
    base=results['P3_reference'];assert results['P0_reference']['beta'].max()<1e-10
    assert all(np.max(np.abs(v['gamma']-base['gamma']))<1e-12 for v in results.values())
    p3=[k for k in results if k.startswith('P3_')];fstack=np.stack([results[k]['fraction'] for k in p3]); valid=np.isfinite(fstack).all(axis=0); spread=np.full(len(meta),np.nan);spread[valid]=np.ptp(fstack[:,valid],axis=0);summary['P3_fraction_spread']=spread
    summary['P3_minus_P2_fraction']=base['fraction']-results['P2_reference']['fraction'];summary['primary_support']=summary.n_species>=5
    # independent explicit pair sums, randomly sample supported cells
    rng=np.random.default_rng(20261204); checks=0;maxerr=0
    for i in rng.choice(np.flatnonzero(summary.primary_support),size=100,replace=False):
        j=np.flatnonzero(M[i]);n=len(j);d=D[np.ix_(j,j)];q=qdata['P3_reference'][j];w=q.mean(0);p=q/n/w;g=sum(d[a,b]/n**2 for a in range(n) for b in range(n));al=sum(w[h]*sum(p[a,h]*p[b,h]*d[a,b] for a in range(n) for b in range(n)) for h in range(16));err=max(abs(g-base['gamma'][i]),abs(al-base['alpha'][i]),abs(g-al-base['beta'][i]));maxerr=max(maxerr,err);checks+=3
    assert maxerr<1e-10
    summary.to_csv(out/'cells.csv',index=False);pd.DataFrame({'species':names,**{c:traits.loc[names,c].to_numpy() for c in COLS},'mapped_cells':M.sum(0),'train':np.isin(names,obs.species.unique()),'P3_slope':np.log(qdata['P3_reference'][:,-1]/qdata['P3_reference'][:,0])/(T[-1]-T[0])}).to_csv(out/'species.csv',index=False)
    np.savez_compressed(out/'relative_profiles_and_fd.npz',species=names,cell=meta.cell.to_numpy(),relative_height_edges=np.linspace(0,1,17),scenario_names=np.array(list(qdata)),q=np.stack(list(qdata.values())),layer_Q=np.stack([v['layer'] for v in results.values()]),layer_CWM=np.stack([v['cwm'] for v in results.values()]),layer_effective=np.stack([v['effective'] for v in results.values()]),layer_mass=np.stack([v['mass'] for v in results.values()]))
    # No raw range masks redistributed. Native equal-area grid, primary maps only.
    fields={'gamma_FD':base['gamma'],'alpha_FD':base['alpha'],'beta_FD':base['beta'],'beta_fraction':base['fraction'],'P2_beta_fraction':results['P2_reference']['fraction'],'P3_fraction_scenario_spread':summary.P3_fraction_spread.to_numpy(),'richness':meta.n_species.to_numpy()}
    for h in range(16):fields[f'layer_{h+1:02d}_RaoQ']=base['layer'][:,h]; fields[f'layer_{h+1:02d}_mass']=base['mass'][:,h]
    with rasterio.open(out/'relative_FD_atlas.tif','w',driver='GTiff',height=int(r['shape'][0]),width=int(r['shape'][1]),count=len(fields),dtype='float32',crs='EPSG:6933',transform=Affine(*r['transform']),nodata=np.nan,compress='deflate') as dst:
        for i,(name,v) in enumerate(fields.items(),1):
            arr=np.full(tuple(r['shape']),np.nan,dtype='float32');mask=summary.primary_support.to_numpy();arr[meta.row[mask],meta.col[mask]]=v[mask];dst.write(arr,i);dst.set_band_description(i,name)
    with rasterio.open(out/'relative_FD_atlas.tif') as ds:
        assert ds.crs.to_epsg()==6933 and ds.count==len(fields)
        for i,(name,v) in enumerate(fields.items(),1):
            assert np.array_equal(ds.read(i)[meta.row[mask],meta.col[mask]],v[mask].astype('float32'),equal_nan=True)
    admitted=summary[summary.primary_support];cols=['P3_reference_gamma','P3_reference_alpha','P3_reference_beta','P3_reference_fraction','P2_reference_fraction','P3_fraction_spread','P3_minus_P2_fraction'];reg=admitted.groupby('region')[cols].mean();reg['cells']=admitted.groupby('region').size();reg['species']= [int(M[summary.primary_support & (summary.region==r)].any(axis=0).sum()) for r in reg.index];reg.to_csv(out/'regional.csv');
    # Compare maps on identical support; top-decile rankings exact cell-ID tiebreak.
    def rho(x,y):return float(spearmanr(x,y).statistic)
    def top(x):return set(admitted.iloc[np.lexsort((admitted.cell.to_numpy(),-np.asarray(x)))[:int(np.ceil(len(admitted)*.1))]].cell)
    f=admitted.P3_reference_fraction;g=admitted.P3_reference_gamma; t1,t2=top(f),top(g); scen={}
    for k in p3:
        a=admitted[k+'_fraction'];t=top(a);scen[k]={'mean_fraction':float(a.mean()),'rho_reference':rho(a,f),'top_decile_jaccard':len(t&t1)/len(t|t1)}
    result={'status':'COMPLETE_RELATIVE_SCENARIO_NOT_VALIDATED_SDM','inputs':HASHES,'source_model':'B3 3-study P0/P2/P3 refit, H Mocoa rounded 26.1396m','n_training_species':12,'n_training_rows':15,'n_training_studies':3,'replay_errors':replay,'mapped_species':len(names),'mapped_cells':len(meta),'primary_cells_ge5':len(admitted),'strict_traits':280,'native_environment_cells':len(e['row']),'species_cell_pairs':int(M.sum()),'mean_primary':{c:float(admitted[c].mean()) for c in cols},'rho_gamma_beta_fraction':rho(g,f),'rho_gamma_beta':rho(g,admitted.P3_reference_beta),'top_gamma_vs_fraction_jaccard':len(t1&t2)/len(t1|t2),'scenario_sensitivity':scen,'direct_audit_checks':checks,'max_direct_error':maxerr,'p0_max_beta':float(results['P0_reference']['beta'].max()),'model_parameters':params,'limits':['Fixed relative q per species in P2/P3: all geographic variation from mapped species composition, not local structural response.','Rao distance uses model predictor traits, hence cannot independently validate trait segregation.','No observed abundance or occupancy, no above-canopy inference.','Only original strict 280 traits used; B7 additions not reconstructed.','B3 fit uses rounded Mocoa canopy scenario; not bit-exact original fit.','No MDD source cross-check or absolute-height result yet.','No significance test on deterministic model maps.']}
    (out/'receipt.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in result.items() if k!='model_parameters'},indent=2),flush=True)
    print(reg,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.inputs,a.out)
