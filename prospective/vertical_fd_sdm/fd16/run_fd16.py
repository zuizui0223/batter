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
for k,ls in vals.items():
 for field in ['gamma','beta','fraction']:
  v=ls[ref][field];cmeta[k+'_'+field]=v
  if field=='fraction':
   ar=np.stack([ls[j][field] for j in p3]);ok=np.isfinite(ar).all(0);low=np.full(len(C),np.nan);high=low.copy();low[ok]=ar[:,ok].min(0);high[ok]=ar[:,ok].max(0);cmeta[k+'_p3_min']=low;cmeta[k+'_p3_max']=high;cmeta[k+'_p3_spread']=high-low;cmeta[k+'_P3_minus_P2']=v-ls[1][field];ck(np.nanmax(ls[0]['beta'])<1e-10)
# Conditional box extrema of beta/gamma (exact independent distance-box fractional optimum).
def bounds(c,l,u,g):
 gl=g*l.sum();gu=g*u.sum();dl=u-l;b=g*c
 bl=max(0.,float(b@np.where(b>=0,l,u)));bu=min(gu,max(0.,float(b@np.where(b>=0,u,l))));
 if gu<=1e-12:return gl,gu,bl,bu,np.nan,np.nan
 if gl<=1e-12:
  pos=u>1e-12;return gl,gu,bl,bu,max(0.,float(c[pos].min())),min(1.,max(0.,float(c[pos].max())))
 def extreme(order,fn):
  den=l.sum()+np.r_[0,np.cumsum(dl[order])];num=c@l+np.r_[0,np.cumsum((c*dl)[order])];return float(fn(num/den))
 o=np.argsort(c);return gl,gu,bl,bu,max(0.,extreme(o,np.min)),min(1.,max(0.,extreme(o[::-1],np.max)))
all_bounds=[];rng=np.random.default_rng(20261204);sample=set(rng.choice(len(C),100,replace=False));verts=0
for ii,mask in enumerate(C):
 idx=np.flatnonzero(mask);nn=len(idx);i,j=np.triu_indices(nn,1);lo=L[np.ix_(idx,idx)][i,j];up=U[np.ix_(idx,idx)][i,j];g=2/nn**2;rec=[]
 for s,qq in enumerate(Q):
  z=qq[idx];w=z.mean(0);c=1-((z/w)@z.T)[i,j];v=bounds(c,lo,up,g);rec.append(v);loG,hiG,loB,hiB,loR,hiR=v;v0=vals['T'][s];v1=vals['Tdisjoint'][s]
  close(np.array([g*lo.sum(),g*(c@lo)]),np.array([v0['gamma'][ii],v0['beta'][ii]]));close(np.array([g*up.sum(),g*(c@up)]),np.array([v1['gamma'][ii],v1['beta'][ii]]));
  for v2 in [v0,v1]:
   ck(loB-1e-10<=v2['beta'][ii]<=hiB+1e-10)
   if np.isfinite(v2['fraction'][ii]):ck(loR-1e-10<=v2['fraction'][ii]<=hiR+1e-10)
  if ii in sample and s==ref:
   # random jointly realizable refinements: each species has a distribution on five hidden Inv subcategories.
   for _ in range(4):
    h=rng.dirichlet(np.ones(5),size=nn)*P1[idx,:1];pp=np.column_stack([h,P1[idx,1:]]);d=cdist(np.sqrt(pp)/np.sqrt(2),np.sqrt(pp)/np.sqrt(2))[i,j];ck(d>=lo-1e-12);ck(d<=up+1e-12);bb=g*(c@d);gg=g*d.sum();ck(loB-1e-10<=bb<=hiB+1e-10);ck(loR-1e-10<=bb/gg<=hiR+1e-10)
  if nn==5 and s==ref and verts<30:
   # enumerate all 2^10 corners, compare independent box exact extrema then physical intersection.
   ds=np.where(np.array(list(itertools.product([False,True],repeat=len(lo)))),up,lo);bg=g*(ds@c);gm=g*ds.sum(1);close([loB,hiB],[max(0.,bg.min()),min(gm.max(),max(0.,bg.max()))]);ok=gm>1e-12
   if ok.any():rr=bg[ok]/gm[ok];close([loR,hiR],[max(0.,rr.min()),min(1.,max(0.,rr.max()))]);verts+=1
 all_bounds.append(rec)
 if ii%1000==0:print('bounds',ii,flush=True)
B=np.array(all_bounds);keys=['gamma_lo','gamma_hi','beta_lo','beta_hi','fraction_lo','fraction_hi'];
for j,k in enumerate(keys):cmeta['resolution_'+k]=B[:,ref,j]
cmeta['resolution_beta_width']=B[:,ref,3]-B[:,ref,2];cmeta['resolution_fraction_width']=B[:,ref,5]-B[:,ref,4];cmeta['resolution_fraction_undefined_possible']=B[:,ref,0]<=1e-12;cmeta['resolution_any_gamma_possible']=B[:,ref,1]>1e-12;cmeta['resolution_possible_positive_beta']=B[:,ref,3]>1e-12;cmeta['resolution_six_P3_beta_lower']=B[:,p3,2].min(1);cmeta['resolution_six_P3_beta_upper']=B[:,p3,3].max(1);ck(B[:,0,3]<1e-10)
cmeta['F_attrition_change']=cmeta.F_fraction-cmeta.full_F_fraction;cmeta['I3_minus_I2']=cmeta.I3_fraction-cmeta.I2_fraction;cmeta['diet_coded_zero']=cmeta.T_gamma<=1e-12
for domain in ['F','A','T','I2','I3']:
 ls=vals[domain];ok=np.isfinite(ls[ref]['fraction']);ids=cmeta.cell.to_numpy();tops=[]
 for j in p3:
  v=ls[j]['fraction'];assert np.array_equal(ok,np.isfinite(v));i=np.flatnonzero(ok);k=math.ceil(.1*len(i));tops.append(set(ids[i[np.lexsort((ids[i],-v[i]))[:k]]]))
 stable=set.intersection(*tops);possible=set.union(*tops);cmeta[domain+'_hotspot_all6']=cmeta.cell.isin(stable);cmeta[domain+'_hotspot_any6']=cmeta.cell.isin(possible)
# Replay limited known context shift, without treating observations as world uncertainty distribution.
rr=csv(z13,'results/region_profiles.csv');saved=csv(z13,'results/regional_fixed_q.csv');ctx=[]
for (pr,ct),d in rr.groupby(['primer','context']):
 w=d.pivot(index='species',columns='order',values='fraction').fillna(0);assert len(w)==6;ix=[list(names).index(s) for s in w.index];x=np.sqrt(w.to_numpy())/np.sqrt(2);dd=cdist(x,x)
 for s,scn in enumerate(sc):
  res=m.evaluate(np.ones((1,len(ix)),bool),q[s,ix],dd,x);v=saved[(saved.primer==pr)&(saved.context==ct)&(saved.scenario==scn)].iloc[0];close([res[k][0] for k in ['gamma','beta','fraction']],[v.gamma,v.beta,v.fraction]);ctx.append({'primer':pr,'context':ct,'scenario':scn,**{k:float(res[k][0]) for k in ['gamma','beta','fraction']}})
pd.DataFrame(ctx).to_csv(O/'limited_context_replay.csv',index=False)
f=f.merge(cmeta.drop(columns=[c for c in cmeta if c in f and c!='cell']),on='cell',how='left',validate='one_to_one');f.to_csv(O/'cells.csv',index=False)
def weights(d,k):
 t=d[['region','row','col']].copy();t['br']=t.row//k;t['bc']=t.col//k;nb=t[['region','br','bc']].drop_duplicates().groupby('region').size();n=t.groupby(['region','br','bc']).region.transform('size');w=1/(t.region.map(nb).to_numpy()*n.to_numpy());return w/w.sum()
def mean(d,c,w=None):
 v=d[c].to_numpy(float);ok=np.isfinite(v);return float(np.average(v[ok],weights=None if w is None else w[ok])) if ok.any() else None
cols=['acoustic_share','diet_ABC_share','common_share','fine_diet_share','direct_archive_share','novel_genus_share','inside_hull_share','inside_box_share','F_fraction','A_fraction','T_fraction','I2_fraction','I3_fraction','I3_p3_spread','I3_P3_minus_P2','I3_minus_I2','F_attrition_change','resolution_beta_width','resolution_fraction_width','Tdisjoint_fraction','resolution_beta_hi','resolution_fraction_hi']
region=[]
for reg,g in [('All',f),*f.groupby('region')]:
 h=g[g.admitted];t={'region':reg,'FD2_cells':len(g),'common_cells':len(h),'coarse_diet_zero':int(h.diet_coded_zero.sum()),'zero_diet_possible_positive_beta':int((h.diet_coded_zero & h.resolution_possible_positive_beta).sum()),'fine_present_cells':int((g.n_fine_diet>0).sum()),'fine_ge3_cells':int((g.n_fine_diet>=3).sum()),'no_direct_cells':int((g.direct_archive_share==0).sum()),'I3_hotspot_stable':int(h.I3_hotspot_all6.sum()),'I3_hotspot_possible':int(h.I3_hotspot_any6.sum())}
 for c in cols:
  d=g if c.endswith('_share') else h;t[c]=mean(d,c);t[c+'_block5']=mean(d,c,weights(d,5));t[c+'_block10']=mean(d,c,weights(d,10))
 t['mean_abs_F_attrition']=float(h.F_attrition_change.abs().mean());t['mean_abs_I3_minus_I2']=float(h.I3_minus_I2.abs().mean());region.append(t)
rg=pd.DataFrame(region);rg.to_csv(O/'regions.csv',index=False)
# Identical-cell map comparisons.
def rho(x,y):
 ok=np.isfinite(x)&np.isfinite(y);return float(spearmanr(x[ok],y[ok]).statistic) if ok.sum()>2 and np.ptp(x[ok])>1e-12 and np.ptp(y[ok])>1e-12 else None
def jac(x,y,ids):
 ok=np.isfinite(x)&np.isfinite(y);x=x[ok];y=y[ok];ids=ids[ok];k=math.ceil(.1*len(x));a=set(ids[np.lexsort((ids,-x))[:k]]);b=set(ids[np.lexsort((ids,-y))[:k]]);return len(a&b)/len(a|b)
compare=[]
for k,l in [('F_fraction','full_F_fraction'),('I3_fraction','I2_fraction'),('T_fraction','Tdisjoint_fraction'),('I3_fraction','I3_p3_spread')]:
 x=cmeta[k].to_numpy();y=cmeta[l].to_numpy();compare.append({'a':k,'b':l,'rho':rho(x,y),'hotspot_jaccard':jac(x,y,cmeta.cell.to_numpy()),'common_finite':int((np.isfinite(x)&np.isfinite(y)).sum())})
pd.DataFrame(compare).to_csv(O/'comparisons.csv',index=False)
fields=['n_species','n_common','admitted','common_share','acoustic_share','diet_ABC_share','fine_diet_share','direct_archive_share','novel_genus_share','inside_hull_share','inside_box_share','F_fraction','A_fraction','T_fraction','I2_fraction','I3_fraction','I3_p3_spread','I3_P3_minus_P2','I3_hotspot_all6','I3_hotspot_any6','F_attrition_change','I3_minus_I2','diet_coded_zero','resolution_beta_lo','resolution_beta_hi','resolution_fraction_lo','resolution_fraction_hi','resolution_fraction_undefined_possible','Tdisjoint_fraction']
with rasterio.open(O/'FD16_evidence_atlas.tif','w',driver='GTiff',height=int(r['shape'][0]),width=int(r['shape'][1]),count=len(fields),dtype='float32',crs='EPSG:6933',transform=Affine(*r['transform']),nodata=np.nan,compress='deflate') as ds:
 for i,k in enumerate(fields,1):
  ar=np.full(tuple(r['shape']),np.nan,dtype='float32');ar[f.row,f.col]=f[k].to_numpy(dtype='float32');ds.write(ar,i);ds.set_band_description(i,k)
with rasterio.open(O/'FD16_evidence_atlas.tif') as ds:
 ck(ds.crs.to_epsg()==6933 and ds.count==len(fields))
 for i,k in enumerate(fields,1):ck(np.array_equal(ds.read(i)[f.row,f.col],f[k].to_numpy(dtype='float32'),equal_nan=True))
# Small full bounds table for all scenarios, no raw membership exported.
bd=pd.DataFrame(B.reshape(-1,6),columns=keys);bd.insert(0,'scenario',np.tile(sc,len(C)));bd.insert(0,'cell',np.repeat(cmeta.cell.to_numpy(),len(sc)));bd.to_csv(O/'resolution_bounds.csv',index=False)
receipt={'status':'COMPLETE_CONDITIONAL_EVIDENCE_AND_RESOLUTION_ATLAS_NO_CALIBRATION','protocol':'50a3002d3af0fae5b3bea017f7383406edd5b46c','source_pins':PINS,'FD2_taxa':len(names),'FD2_cells':len(f),'FD12_common_taxa':int(common.sum()),'FD12_cells':len(C),'evidence_roster_counts':species.evidence_class.value_counts().to_dict(),'direct_archive_taxa':int(species.evidence_class.isin(['development','external_capture']).sum()),'hull_taxa':int(hull.sum()),'box_taxa':int(box.sum()),'fine_diet_names':sorted(f1),'fine_diet_common_ABC':int((fineok&common).sum()),'comparisons':compare,'all_summary':rg.iloc[0].to_dict(),'checks':checks,'max_error':err,'exact_vertex_cells':verts,'limitations':['No fitted or calibrated uncertainty; conditional q and equal mapped species weights.','Evidence labels limited to FD2 development and FD4 archive, not exhaustive published records.','Elton ABC not purely measured; fixed broad shares assumed for refinement bound.','Pairwise box outer bound; endpoints need not be realizable; disjoint scenario is realizable but hypothetical.','Fine diet coverage is taxon-level only, not local measurements.','No region or season dependent q, resource availability, or observed height inferred.']}
(O/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n');print(rg[['region','FD2_cells','common_cells','direct_archive_share','novel_genus_share','inside_hull_share','fine_diet_share','coarse_diet_zero','zero_diet_possible_positive_beta','I3_fraction','I3_p3_spread','I3_P3_minus_P2','I3_hotspot_stable','I3_hotspot_possible','resolution_beta_width','resolution_fraction_width']].to_string(index=False));print(json.dumps({'checks':checks,'max_error':err,'vertices':verts,'comparisons':compare},indent=2))
