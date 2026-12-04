"""FD20: forward observation sensitivity, NOT calibrated detection or ecological fit.
Frozen protocol 703d77bdb8200e36adcb2a1e8f85846168e90ec7.
"""
from pathlib import Path
import hashlib,io,zipfile,json,sys,importlib.util,math
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import rasterio
from rasterio.transform import Affine
P=Path(__file__).resolve().parent; DATA=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data'); O=P/'results'; O.mkdir(exist_ok=True)
PINS={'bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','bat_vertical_fd_FD3.zip':'00bb1bb99f309d3e8424c959ef2d6ed706ed7b4be7743b1d3d8558f54c1d9e96','bat_vertical_fd_FD16.zip':'89d4e9d586f9d2fed65590ac72029306a48802447031d240957b9233f9f63cad','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','fd12-elton-pinned.zip':'808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd','fd20-playback-intake.zip':'f823595bacd6861843170f3679a19355a58b55d4cf5962a0ebedfae112c7b024'}
checks=0;maxerr=0.
def ck(v):
 global checks
 assert np.all(v);checks+=np.asarray(v).size
def close(a,b,tol=1e-10):
 global checks,maxerr
 a,b=np.asarray(a),np.asarray(b);ck(a.shape==b.shape);ck(np.array_equal(np.isnan(a),np.isnan(b)));valid=np.isfinite(a)&np.isfinite(b);v=float(np.max(np.abs(a[valid]-b[valid]))) if valid.any() else 0.;assert v<=tol,v;checks+=a.size;maxerr=max(maxerr,v)
Z={}
for n,h in PINS.items():
 p=DATA/n;ck(hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==h);z=zipfile.ZipFile(p);ck(z.testzip() is None);Z[n]=z
z2,z3,z16,za,ze,zint=Z.values()
for z,manifest in [(z2,'manifest.json'),(z3,'fd3/manifest.json'),(z16,'manifest.json')]:
 man=json.loads(z.read(manifest)); records=[(f['path'],f['sha256']) for f in man['files']] if 'files' in man else [(k,v['sha256'] if isinstance(v,dict) else v) for k,v in man.items()]
 for k,h in records:ck(hashlib.sha256(z.read(k)).hexdigest()==h)
intake=json.loads(zint.read('receipt.json'));ck(len(intake['files'])==0);ck(len(intake['errors'])==2)
work=P/'inputs'/'fd2';work.mkdir(parents=True,exist_ok=True)
for k in ['run.py','b3_subset.json']:(work/k).write_bytes(z2.read(k))
spec=importlib.util.spec_from_file_location('fd2',work/'run.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
tr,r,e,tree,obs=m.load_inputs(DATA);names,M,meta=m.membership(r,e,tr,tree);ck(len(names)==245)
b=z2.read('results/relative_profiles_and_fd.npz');ck(hashlib.sha256(b).hexdigest()=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf');a=np.load(io.BytesIO(b),allow_pickle=False);ck(np.array_equal(names,a['species']));ck(np.array_equal(meta.cell,a['cell']));sc=list(a['scenario_names']);p3=[i for i,s in enumerate(sc) if s.startswith('P3_')];ref=sc.index('P3_reference');p0=sc.index('P0_reference');ck(len(p3)==6)
def csv(z,n):return pd.read_csv(z.open(n))
S=csv(z16,'results/species_support.csv').set_index('species').loc[names];common=S.three_domains.to_numpy(bool);cn=names[common];ck(len(cn)==146);Q=a['q'][:,common];close(Q.sum(-1),np.ones(Q.shape[:2]));old=csv(z16,'results/cells.csv');f=old[old.admitted].reset_index(drop=True);sel=(M.sum(1)>=5)&(M[:,common].sum(1)>=5)&(M[:,common].sum(1)/M.sum(1)>=.5);C0=M[sel][:,common];ck(len(C0)==4042);ck(np.array_equal(meta.cell[sel],f.cell));ck(np.array_equal(C0.sum(1),f.n_common))
H=csv(z3,'fd3/results/cells.csv').set_index('cell').loc[f.cell,'H_mean_m'].to_numpy();ck(np.isfinite(H)&(H>0));fx=np.log(tr[m.COLS]);F=((fx-fx.mean())/fx.std(ddof=0)).loc[cn].to_numpy();ac=csv(za,'candidate_table.csv');ac['name']=ac.Species.str.strip().str.lower().str.replace(r'\s+','_',regex=True);ac=ac.set_index('name');ax=np.log(ac[['PF','Band','Call  Dur']].to_numpy(float));A=pd.DataFrame((ax-ax.mean(0))/ax.std(0),index=ac.index).loc[cn].to_numpy();pf=ac.loc[cn,'PF'].to_numpy(float);el=pd.read_csv(ze.open('MamFuncDat.txt'),sep='\t',encoding='latin1');el=el[el.Scientific.notna()].copy();el['species']=el.Scientific.str.strip().str.lower().str.replace(r'\s+','_',regex=True);el=el.set_index('species');dcols=['Diet-'+k for k in ['Inv','Vend','Vect','Vfish','Vunk','Scav','Fruit','Nect','Seed','PlantO']];PP=el.loc[cn,dcols].to_numpy(float)/100;close(PP.sum(1),np.ones(len(cn)));ck(el.loc[cn,'Diet-Certainty'].eq('ABC').all());iu=np.triu_indices(len(cn),1);norm=lambda d:d/d[iu].mean();DF=cdist(F,F);DA=cdist(A,A);DT=cdist(np.sqrt(PP)/np.sqrt(2),np.sqrt(PP)/np.sqrt(2));D3=(norm(DF)+norm(DA)+norm(DT))/3;close(m.evaluate(C0,Q[ref],D3,F)['fraction'],f.I3_fraction.to_numpy());print('FD16 replay passed',flush=True)
# Entling et al. 2026 Table 1 literal printed coefficients. dB relative, not sound source level.
freqs=np.array([10.,20.,30.,40.,50.]);slopes={'open':np.array([8.90,10.55,12.20,13.85,15.50]),'forest':np.array([9.34,12.15,13.96,16.27,18.58])}
def radius(pf,hab,loss=40.,pen=0.):
 ck((pf>=10)&(pf<=50));return np.exp((loss-.58-pen)/np.interp(pf,freqs,slopes[hab]))
rr=[]
for freq in freqs:
 for loss in [30,40,50]:
  ro=radius(np.array([freq]),'open',loss)[0];rf=radius(np.array([freq]),'forest',loss)[0];rr.append(dict(kHz=freq,loss_dB=loss,R_open_m=ro,R_forest_m=rf,ratio_open_forest=ro/rf,area_ratio=(ro/rf)**2,sphere_ratio=(ro/rf)**3))
pd.DataFrame(rr).to_csv(O/'source_equation_ranges.csv',index=False)
rr=[]
for freq,hab,reported in [(10,'open',84),(10,'forest',68),(30,'open',25),(30,'forest',17),(50,'open',12.7),(50,'forest',8.3)]:
 val=radius(np.array([freq]),hab)[0];rr.append(dict(kHz=freq,habitat=hab,published_prose_m=reported,table1_replay_m=val,delta_m=val-reported))
pd.DataFrame(rr).to_csv(O/'source_prose_comparison.csv',index=False)
keep=(pf>=10)&(pf<=50);names1=cn[keep];freq=pf[keep];Q=Q[:,keep];C1=C0[:,keep];Ds={k:d[np.ix_(keep,keep)] for k,d in [('F',DF),('A',DA),('I3',D3)]};ns=len(names1)
settings={'forest_forest':('forest','forest',40,0,0,False),'forest_open':('forest','open',40,0,0,False),'open_forest':('open','forest',40,0,0,False),'open_open':('open','open',40,0,0,False),'constant_30kHz':('forest','forest',40,0,0,True),'upper_loss10':('forest','forest',40,0,10,False),'lower_loss10':('forest','forest',40,10,0,False),'loss30':('forest','forest',30,0,0,False),'loss50':('forest','forest',50,0,0,False)}
def areas(Hh,setting):
 lo,hi,L,pL,pU,con=setting;ff=np.full_like(freq,30.) if con else freq;R=np.column_stack([radius(ff,lo,L,pL),radius(ff,hi,L,pU)]);heights=Hh[:,None]*(np.arange(16)+.5)/16.;det=np.column_stack([np.full(len(Hh),1.5),.85*Hh]);delta=heights[:,None,:]-det[:,:,None];return [np.pi*np.maximum(0.,R[None,:,j,None]**2-delta[:,j,None,:]**2) for j in range(2)]
valid=np.ones_like(C1,bool)
for s,setting in settings.items():
 ar=areas(H,setting);valid&=(ar[0]+ar[1]).sum(2)>0;del ar
C2=C1&valid;n0=C0.sum(1);n2=C2.sum(1);ad=(n2>=5)&(n2/n0>=.5);ck(ad.sum()>0);print('support',ns,'species',ad.sum(),'cells; no detection pair attrition',int((C1&~valid).sum()),flush=True)
cell=f.loc[ad,['cell','row','col','region','lon','lat','n_common','I3_fraction','direct_archive_share']].copy().reset_index(drop=True);HH=H[ad];C=C2[ad];nn=C.sum(1);eq=C/nn[:,None];cell['H_mean_m']=HH;cell['n_frequency']=nn;cell['frequency_support_share']=nn/cell.n_common;N=len(cell)
def eval_joint(J,D):
 close(J.sum((1,2)),np.ones(len(J)),tol=1e-9);p=J.sum(2);w=J.sum(1);g=np.sum((p@D)*p,axis=1);al=np.zeros(len(J))
 for j in range(2):
  ph=np.divide(J[:,:,j],w[:,j,None],out=np.zeros_like(p),where=w[:,j,None]>0);al+=w[:,j]*np.sum((ph@D)*ph,axis=1)
 b=g-al;ck(b>=-1e-10);b=np.maximum(b,0);fr=np.divide(b,g,out=np.full_like(b,np.nan),where=g>1e-12);ck(fr[np.isfinite(fr)]<=1+1e-10);return g,b,fr
rows=[];maps={};rng=np.random.default_rng(20261204);audit_ix=rng.choice(N,30,replace=False);species_area=[]
blocks=cell.assign(br=cell.row//5,bc=cell.col//5);nr=cell.region.nunique();sizes=blocks.groupby(['region','br','bc']).size();nb=sizes.groupby(level=0).size();weights=np.array([1/nr/nb[rg]/sizes.loc[(rg,b,c)] for rg,b,c in blocks[['region','br','bc']].itertuples(index=False,name=None)]);close(weights.sum(),1.)
q2=Q.reshape(len(sc),ns,2,8).sum(3);eco={}
for i in [p0]+p3:
 J=eq[:,:,None]*q2[i][None,:,:];eco[i]={k:eval_joint(J,d) for k,d in Ds.items()}
ck(np.max(eco[p0]['I3'][1])<1e-10)
def add_metrics(setting,i,k,wtype,fr,g,b,base):
 ck(np.isfinite(fr)&np.isfinite(base));dd=fr-base
 top=lambda x:set(cell.cell.to_numpy()[np.lexsort((cell.cell.to_numpy(),-x))[:math.ceil(.1*N)]])
 rho=float(spearmanr(fr,base).statistic) if np.ptp(base)>1e-12 and np.ptp(fr)>1e-12 else None;t1,t2=top(fr),top(base);jac=len(t1&t2)/len(t1|t2) if np.ptp(base)>1e-12 and np.ptp(fr)>1e-12 else None
 for rg in ['ALL_CELL','ALL_REGION_BLOCK']+sorted(cell.region.unique()):
  mask=np.ones(N,bool) if rg.startswith('ALL_') else cell.region.eq(rg).to_numpy();w=weights[mask] if rg=='ALL_REGION_BLOCK' else np.ones(mask.sum());w=w/w.sum();av=lambda x:float(w@x[mask]);rows.append(dict(setting=setting,profile=sc[i],domain=k,weighting=wtype,region=rg,cells=int(mask.sum()),eco_fraction=av(base),recorded_fraction=av(fr),delta=av(dd),mean_abs_delta=av(np.abs(dd)),gamma=av(g),beta=av(b),positive_fraction_cells=int((fr[mask]>1e-10).sum()),higher_cells=int((dd[mask]>1e-10).sum()),rho_vs_ecological=rho if rg=='ALL_CELL' else None,top_decile_jaccard=jac if rg=='ALL_CELL' else None))
 if k=='I3' and wtype=='equal_species' and i in [ref,p0]:maps[setting+'__'+sc[i]]=fr;maps['eco__'+sc[i]]=base
 if k=='I3' and wtype=='joint' and i in [ref,p0]:maps['joint__'+setting+'__'+sc[i]]=fr
for s,setting in settings.items():
 ar=areas(HH,setting);idxs=([p0]+p3) if s in ['forest_forest','forest_open'] else [p0,ref]
 for i in idxs:
  B=np.stack([np.einsum('nsh,sh->ns',v,Q[i],optimize=True) for v in ar],axis=2);total=B.sum(2);ck(total[C]>0);Pobs=np.divide(B,total[:,:,None],out=np.zeros_like(B),where=total[:,:,None]>0);J=eq[:,:,None]*Pobs;Jjoint=B*C[:,:,None];Jjoint/=Jjoint.sum((1,2))[:,None,None]
  for k,d in Ds.items():
   g,b,fr=eval_joint(J,d);base=eco[i][k][2];close(g,eco[i][k][0]);add_metrics(s,i,k,'equal_species',fr,g,b,base)
   for ii in audit_ix:
    jj=np.flatnonzero(C[ii]);p=J[ii,jj];dd=d[np.ix_(jj,jj)];pa=p.sum(1);w=p.sum(0);directg=sum(pa[x]*pa[y]*dd[x,y] for x in range(len(jj)) for y in range(len(jj)));directa=sum(sum(p[x,h]*p[y,h]*dd[x,y] for x in range(len(jj)) for y in range(len(jj)))/w[h] for h in range(2) if w[h]>0);close([directg,max(0,directg-directa)],[g[ii],b[ii]])
   if i==p0 and s=='constant_30kHz':ck(b<1e-10)
  g,b,fr=eval_joint(Jjoint,Ds['I3']);add_metrics(s,i,'I3','joint',fr,g,b,eco[i]['I3'][2]);
  if i==ref:
   lo,hi,L,pL,pU,con=setting;ff=np.full_like(freq,30) if con else freq
   for ii in audit_ix[:5]:
    for j in np.flatnonzero(C[ii])[:3]:
     for h,(hab,pen,det) in enumerate([(lo,pL,1.5),(hi,pU,.85*HH[ii])]):
      rad=math.exp((L-.58-pen)/float(np.interp(ff[j],freqs,slopes[hab])));aa=sum(Q[i,j,k]*math.pi*max(0.,rad*rad-(HH[ii]*(k+.5)/16-det)**2) for k in range(16));close(aa,B[ii,j,h],tol=1e-8)
   if s=='forest_forest':
    for j,name in enumerate(names1):
     ok=C[:,j];species_area.append(dict(species=name,PF_kHz=freq[j],cells=int(ok.sum()),mean_total_expected_area_m2=float(total[ok,j].mean()) if ok.any() else None,mean_recorded_upper_share=float(Pobs[ok,j,1].mean()) if ok.any() else None,ecological_upper_share=float(q2[i,j,1])))
   tmp=B*C[:,:,None]*7;tmp/=tmp.sum((1,2))[:,None,None];close(tmp,Jjoint)
 del ar
 print('completed',s,flush=True)
summary=pd.DataFrame(rows);summary.to_csv(O/'summary.csv',index=False);pd.DataFrame(species_area).to_csv(O/'species_area.csv',index=False);cell['eco_I3_two_layer']=maps['eco__P3_reference'];cell['FD16_I3_16layer']=cell.I3_fraction
for k,v in maps.items():cell[k]=v
cell['forest_minus_eco']=cell.forest_forest__P3_reference-cell.eco__P3_reference;cell['mixed_minus_eco']=cell.forest_open__P3_reference-cell.eco__P3_reference;cell.to_csv(O/'cells.csv',index=False)
cols=['n_frequency','frequency_support_share','H_mean_m','eco__P3_reference','forest_forest__P3_reference','forest_open__P3_reference','open_forest__P3_reference','forest_forest__P0_reference','forest_open__P0_reference','constant_30kHz__P0_reference','joint__forest_forest__P3_reference','joint__forest_open__P3_reference','forest_minus_eco','mixed_minus_eco'];path=O/'FD20_observation_scenarios.tif'
with rasterio.open(path,'w',driver='GTiff',height=int(r['shape'][0]),width=int(r['shape'][1]),count=len(cols),dtype='float32',crs='EPSG:6933',transform=Affine(*r['transform']),nodata=np.nan,compress='deflate') as dst:
 for i,k in enumerate(cols,1):
  arr=np.full(tuple(r['shape']),np.nan,dtype='float32');arr[cell.row,cell.col]=cell[k].to_numpy('float32');dst.write(arr,i);dst.set_band_description(i,k)
with rasterio.open(path) as ds:
 ck(ds.crs.to_epsg()==6933);ck(ds.count==len(cols))
 for i,k in enumerate(cols,1):ck(np.array_equal(ds.read(i)[cell.row,cell.col],cell[k].to_numpy('float32'),equal_nan=True))
sp=pd.DataFrame(species_area).dropna();rho_area=float(spearmanr(sp.PF_kHz,sp.mean_total_expected_area_m2).statistic)
rec={'status':'COMPLETE_PUBLISHED_EQUATION_FORWARD_SCENARIO_NO_CALIBRATION','protocol':'703d77bdb8200e36adcb2a1e8f85846168e90ec7','pins':PINS,'raw_supplements':intake,'frequency_supported_taxa':ns,'active_taxa':int(C.any(0).sum()),'original_taxa':len(cn),'original_cells':len(C0),'admitted_cells':N,'frequency_excluded_pairs':int(C0.sum()-C1.sum()),'zero_support_pairs':int((C1&~valid).sum()),'mean_coverage':float(cell.frequency_support_share.mean()),'frequency_range_kHz':[float(freq.min()),float(freq.max())],'species_area_rho':rho_area,'checks':checks,'max_error':maxerr,'raster_bands':len(cols),'scope':'Published equation scenario only; no estimated detection probability, local forest calibration or ecological FD. Fixed species mass vs expected detection-weighted mass separate. No new q fit. Original Table 1 values literal; prose discrepancy preserved.'};(O/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2));print(summary.query("region=='ALL_CELL' and domain=='I3' and weighting=='equal_species' and profile in ['P0_reference','P3_reference']").to_string(index=False))
