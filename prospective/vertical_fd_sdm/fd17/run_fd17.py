"""FD17: prioritization proxy, not calibrated information gain. See PROTOCOL.md."""
from pathlib import Path
import hashlib,io,zipfile,json,sys,importlib.util,math
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import rasterio
from rasterio.transform import Affine
P=Path(__file__).resolve().parent; O=P/'results'; O.mkdir(exist_ok=True); DATA=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
PINS={'bat_vertical_fd_FD16.zip':'89d4e9d586f9d2fed65590ac72029306a48802447031d240957b9233f9f63cad','bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','fd12-elton-pinned.zip':'808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd'}
Z={};checks=0;maxerr=0.
def ck(x):
 global checks
 assert np.all(x);checks+=np.asarray(x).size
def close(a,b,tol=1e-10):
 global maxerr,checks
 a,b=np.asarray(a),np.asarray(b);ck(a.shape==b.shape);ck(np.array_equal(np.isnan(a),np.isnan(b)));v=np.isfinite(a)&np.isfinite(b);e=np.max(np.abs(a[v]-b[v])) if v.any() else 0.;ck(e<=tol);checks+=a.size;maxerr=max(maxerr,float(e))
for name,h in PINS.items():
 p=DATA/name;ck(hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==h);z=zipfile.ZipFile(p);ck(z.testzip() is None);Z[name]=z
z16,z2,za,ze=Z.values()
def csv(z,n):return pd.read_csv(z.open(n))
for f in json.loads(z16.read('manifest.json'))['files']:ck(hashlib.sha256(z16.read(f['path'])).hexdigest()==f['sha256'])
work=P/'inputs'/'fd2';work.mkdir(parents=True,exist_ok=True)
for k in ['run.py','b3_subset.json']:(work/k).write_bytes(z2.read(k))
spec=importlib.util.spec_from_file_location('fd2',work/'run.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
tr,r,e,tree,obs=m.load_inputs(DATA);names,M,meta=m.membership(r,e,tr,tree);ck(len(names)==245);a=np.load(io.BytesIO(z2.read('results/relative_profiles_and_fd.npz')),allow_pickle=False);ck(np.array_equal(a['species'],names));ck(np.array_equal(a['cell'],meta.cell));sc=list(a['scenario_names']);p3=[i for i,s in enumerate(sc) if s.startswith('P3_')];ck(len(p3)==6);ref=p3.index(sc.index('P3_reference'))
S=csv(z16,'results/species_support.csv').set_index('species').loc[names];common=S.three_domains.to_numpy(bool);cn=names[common];ck(len(cn)==146);S=S.loc[cn];Q=a['q'][p3][:,common];close(Q.sum(-1),np.ones(Q.shape[:2]));old=csv(z16,'results/cells.csv');f=old[old.admitted].reset_index(drop=True);sel=(M.sum(1)>=5)&(M[:,common].sum(1)>=5)&(M[:,common].sum(1)/M.sum(1)>=.5);C=M[sel][:,common];ck(len(C)==4042);ck(np.array_equal(meta.cell[sel],f.cell));ck(np.array_equal(C.sum(1),f.n_common));n=len(cn);N=len(C);regions=sorted(f.region.unique());direct=S.evidence_class.isin(['development','external_capture']).to_numpy();fine=S.fine_diet_archive.to_numpy(bool)
fx=np.log(tr[m.COLS]);F=((fx-fx.mean())/fx.std(ddof=0)).loc[cn].to_numpy();ac=csv(za,'candidate_table.csv');ac['name']=ac.Species.str.strip().str.lower().str.replace(r'\s+','_',regex=True);ac=ac.set_index('name');ax=np.log(ac[['PF','Band','Call  Dur']].to_numpy(float));A=pd.DataFrame((ax-ax.mean(0))/ax.std(0),index=ac.index).loc[cn].to_numpy();el=pd.read_csv(ze.open('MamFuncDat.txt'),sep='\t',encoding='latin1');el=el[el.Scientific.notna()].copy();el['species']=el.Scientific.str.strip().str.lower().str.replace(r'\s+','_',regex=True);el=el.set_index('species');dcols=['Diet-'+k for k in ['Inv','Vend','Vect','Vfish','Vunk','Scav','Fruit','Nect','Seed','PlantO']];PP=el.loc[cn,dcols].to_numpy(float)/100;close(PP.sum(1),np.ones(n));ck(el.loc[cn,'Diet-Certainty'].eq('ABC').all());L=cdist(np.sqrt(PP)/np.sqrt(2),np.sqrt(PP)/np.sqrt(2));U=np.sqrt(np.maximum(0,1-np.sqrt(PP[:,1:])@np.sqrt(PP[:,1:]).T));np.fill_diagonal(U,0);W=np.maximum(0,U-L);ck(U>=L-1e-12);iu=np.triu_indices(n,1);norm=lambda d:d/d[iu].mean();D=(norm(cdist(F,F))+norm(cdist(A,A))+norm(L))/3
vals=[m.evaluate(C,q,D,F) for q in Q];fra=np.stack([v['fraction'] for v in vals]);close(vals[ref]['beta'],f.I3_beta.to_numpy());close(fra.min(0),f.I3_p3_min.to_numpy());close(fra.max(0),f.I3_p3_max.to_numpy());close(m.evaluate(C,np.full((n,16),1/16),D,F)['beta'],np.zeros(N));tops=[set(f.cell.to_numpy()[np.lexsort((f.cell.to_numpy(),-v))[:math.ceil(.1*N)]]) for v in fra];stable=f.cell.isin(set.intersection(*tops)).to_numpy();ck(np.array_equal(stable,f.I3_hotspot_all6));ck(stable.sum()==330)
def weights(grain=5,target='all',equal=False):
 mask=np.ones(N,bool) if target!='stable' else stable;w=np.zeros(N)
 if equal:w[mask]=1/mask.sum()
 else:
  d=f.loc[mask,['region','row','col']].copy();d['br']=d.row//grain;d['bc']=d.col//grain;nr=d.region.nunique();b=d.groupby(['region','br','bc']).size();nb=b.groupby(level=0).size();w[mask]=[1/nr/nb[rg]/b.loc[(rg,br,bc)] for rg,br,bc in d[['region','br','bc']].itertuples(index=False,name=None)]
 if target=='min':w*=fra.min(0)
 w/=w.sum();close(w.sum(),1.);return w
weights_by={'primary':weights(target='min'),'geographic_only':weights(),'block10':weights(10,'min'),'equal_cell':weights(target='min',equal=True),'stable_hotspots':weights(target='stable')}
mat={k:np.zeros((n,n)) for k in weights_by};regmat={rg:np.zeros((n,n)) for rg in regions};scmat=[np.zeros((n,n)) for _ in Q];dietmat=np.zeros((n,n));dietreg={rg:np.zeros((n,n)) for rg in regions};rng=np.random.default_rng(20261204);sample=set(rng.choice(N,40,replace=False));cellparts=[];fw=weights_by['primary'];cstat=[]
for k,mask in enumerate(C):
 ix=np.flatnonzero(mask);a0,b0=np.triu_indices(len(ix),1);ii,jj=ix[a0],ix[b0];g=2/len(ix)**2;qq=Q[:,ix,:];w=qq.mean(1);coef=g*(1-np.einsum('sih,sjh->sij',qq/w[:,None,:],qq))[:,a0,b0];b=coef*D[ii,jj];close(b.sum(1),np.array([v['beta'][k] for v in vals]));aabs=np.abs(b);den=aabs.sum(1);ck((den>1e-12).all());lev=aabs/den[:,None];l=lev.mean(0);close(l.sum(),1.);dw=np.abs(coef)*W[ii,jj];den2=dw.sum(1);dl=np.divide(dw,den2[:,None],out=np.zeros_like(dw),where=den2[:,None]>1e-12).mean(0);ck(dl.sum()<=1+1e-10)
 for key,ww in weights_by.items():mat[key][ii,jj]+=ww[k]*l
 rg=f.region.iat[k];regmat[rg][ii,jj]+=fw[k]*l;dietmat[ii,jj]+=fw[k]*dl;dietreg[rg][ii,jj]+=fw[k]*dl
 for s in range(len(Q)):scmat[s][ii,jj]+=fw[k]*lev[s]
 if k in sample:
  qq0=qq[ref];w0=qq0.mean(0);manual=np.array([g*(1-sum(qq0[a,h]*qq0[b,h]/w0[h] for h in range(16)))*D[i,j] for a,b,i,j in zip(a0,b0,ii,jj)]);close(manual,b[ref]);close(np.abs(manual)/np.abs(manual).sum(),lev[ref])
 cellparts.append((ii,jj,l,dl));cstat.append((float(l[~(direct[ii]&direct[jj])].sum()),float(dl[~(fine[ii]&fine[jj])].sum())))
close(sum(regmat.values()),mat['primary']);close(sum(dietreg.values()),dietmat);close(sum(scmat)/6,mat['primary']);close(mat['primary'].sum(),1.)
def endpoint(A,seen):
 miss=~seen;mi=miss[:,None].astype(int)+miss[None,:].astype(int);b=np.divide(A,mi,out=np.zeros_like(A),where=mi>0);v=(b.sum(0)+b.sum(1))*miss;close(v.sum(),A[mi>0].sum());return v
def order(score,cand):return cand[np.lexsort((cn[cand],-score[cand]))]
def metrics(A,seen,chosen,geo):
 v=endpoint(A,seen);z=seen.copy();z[chosen]=True;before=A[seen[:,None]&seen[None,:]].sum();after=A[z[:,None]&z[None,:]].sum();missing=A.sum()-before;return dict(endpoint_gain=float(v[chosen].sum()/v.sum()) if v.sum()>1e-12 else np.nan,fully_represented_pair_gain=float((after-before)/missing) if missing>1e-12 else np.nan,baseline_pair_share=float(before/A.sum()) if A.sum()>1e-12 else np.nan,new_pair_share=float(after/A.sum()) if A.sum()>1e-12 else np.nan,baseline_species_share=float(geo@seen),new_species_share=float(geo@z))
def frequency(w):return w@(C/C.sum(1)[:,None])
def greedy(A,seen,cand,budget):
 z=seen.copy();picked=[];G=A+A.T
 for _ in range(budget):
  score=G@z;eligible=np.array([j for j in cand if not z[j]]);j=order(score,eligible)[0];picked.append(j);z[j]=True
 return np.array(picked)
plans=[];lists=[];regional=[];stability=[];primary={};scoretables=[]
for obj,seen,main,reg in [('vertical',direct,mat['primary'],regmat),('fine_diet',fine,dietmat,dietreg)]:
 cand=np.flatnonzero(~seen&C.any(0));v=endpoint(main,seen);geo=frequency(fw);rank=order(v,cand);frank=order(geo,cand);gr=greedy(main,seen,cand,30);primary[obj]=rank
 for i,j in enumerate(rank):scoretables.append({'objective':obj,'species':cn[j],'endpoint_leverage':v[j],'geographic_frequency':geo[j],'rank':i+1})
 for budget in [5,10,20,30]:
  for method,o in [('functional',rank),('geographic',frank),('both_endpoint_greedy',gr)]:
   ss=o[:budget];mm=metrics(main,seen,ss,geo);plans.append(dict(objective=obj,budget=budget,method=method,**mm));lists.extend(dict(objective=obj,budget=budget,method=method,rank=i+1,species=cn[j]) for i,j in enumerate(ss))
  draws=np.stack([rng.choice(cand,size=budget,replace=False) for _ in range(1999)]);rnd=v[draws].sum(1)/v.sum();ck((rnd<=v[rank[:budget]].sum()/v.sum()+1e-12).all());plans.append(dict(objective=obj,budget=budget,method='random',endpoint_gain=rnd.mean(),random_p025=np.quantile(rnd,.025),random_p975=np.quantile(rnd,.975)))
 for rg in regions:
  w=fw*(f.region.to_numpy()==rg);w/=w.sum();rgfreq=frequency(w);rv=endpoint(reg[rg],seen);rc=np.flatnonzero(~seen&C[f.region.eq(rg)].any(0));rr=order(rv,rc)[:5]
  for method,ss in [('global_functional20',rank[:20]),('regional_functional5',rr),('global_geographic20',frank[:20])]:regional.append(dict(objective=obj,region=rg,method=method,budget=len(ss),**metrics(reg[rg],seen,ss,rgfreq),species=';'.join(cn[ss])))
 if obj=='vertical':
  for key,A0 in list(mat.items())+[(sc[p3[i]],A0) for i,A0 in enumerate(scmat)]:
   s=endpoint(A0,seen);rr=order(s,cand);t0=set(rank[:20]);t1=set(rr[:20]);stability.append(dict(setting=key,rho=float(spearmanr(v[cand],s[cand]).statistic),top20_overlap=len(t0&t1),jaccard=len(t0&t1)/len(t0|t1)))
out=f[['cell','row','col','region','lon','lat','I3_fraction','I3_p3_min','I3_hotspot_all6','n_common']].copy();out['priority_weight']=fw;out['unresolved_vertical_pair_share']=np.array(cstat)[:,0];out['unresolved_fine_diet_leverage']=np.array(cstat)[:,1]
for obj,seen in [('vertical',direct),('fine_diet',fine)]:
 z=seen.copy();z[primary[obj][:20]]=True;pre=[];post=[];sp0=[];sp1=[]
 for k,(ii,jj,l,dl) in enumerate(cellparts):
  v=l if obj=='vertical' else dl;den=v.sum();pre.append(v[seen[ii]&seen[jj]].sum()/den if den>1e-12 else np.nan);post.append(v[z[ii]&z[jj]].sum()/den if den>1e-12 else np.nan);sp0.append(seen[C[k]].mean());sp1.append(z[C[k]].mean())
 out[obj+'_pair_before']=pre;out[obj+'_pair_after20']=post;out[obj+'_pair_gain20']=out[obj+'_pair_after20']-out[obj+'_pair_before'];out[obj+'_species_before']=sp0;out[obj+'_species_after20']=sp1;ck(out[obj+'_pair_gain20'].dropna()>=-1e-12)
 agg=mat['primary'] if obj=='vertical' else dietmat;den=np.array([x[2 if obj=='vertical' else 3].sum() for x in cellparts]);close(np.nansum(out[obj+'_pair_gain20']*den*fw),agg[z[:,None]&z[None,:]].sum()-agg[seen[:,None]&seen[None,:]].sum());close(fw@out[obj+'_species_after20'],frequency(fw)@z)
for name,data in [('budgets',plans),('priority_lists',lists),('regional',regional),('stability',stability),('species_scores',scoretables)]:pd.DataFrame(data).to_csv(O/(name+'.csv'),index=False)
out.to_csv(O/'cells.csv',index=False);cols=['I3_fraction','priority_weight','unresolved_vertical_pair_share','unresolved_fine_diet_leverage','vertical_pair_before','vertical_pair_after20','vertical_pair_gain20','fine_diet_pair_before','fine_diet_pair_after20','fine_diet_pair_gain20','vertical_species_after20','fine_diet_species_after20'];path=O/'FD17_priority.tif'
with rasterio.open(path,'w',driver='GTiff',height=int(r['shape'][0]),width=int(r['shape'][1]),count=len(cols),dtype='float32',crs='EPSG:6933',transform=Affine(*r['transform']),nodata=np.nan,compress='deflate') as dst:
 for i,col in enumerate(cols,1):
  v=np.full(tuple(r['shape']),np.nan,dtype='float32');v[out.row,out.col]=out[col].to_numpy('float32');dst.write(v,i);dst.set_band_description(i,col)
with rasterio.open(path) as ds:
 ck(ds.crs.to_epsg()==6933);ck(ds.count==len(cols));
 for i,col in enumerate(cols,1):ck(np.array_equal(ds.read(i)[out.row,out.col],out[col].to_numpy('float32'),equal_nan=True))
receipt={'status':'COMPLETE_PRIORITY_PROXY_NOT_CALIBRATED_INFORMATION_GAIN','protocol':'23603bed3bd8556dddab149c84c05bf1b0894a98','pins':PINS,'common_taxa':n,'admitted_cells':N,'active_taxa':int(C.any(0).sum()),'direct_taxa':int(direct.sum()),'fine_taxa':int(fine.sum()),'candidate_vertical':int((~direct&C.any(0)).sum()),'candidate_fine_diet':int((~fine&C.any(0)).sum()),'six_scenarios':len(Q),'stable_hotspots':int(stable.sum()),'region_priority_weights':{rg:float(fw[f.region.eq(rg)].sum()) for rg in regions},'checks':checks,'max_error':maxerr,'scope':'Conditional fixed model leverage; not actual uncertainty reduction, field feasibility, data availability, or calibration. Fine diet is taxon archive flag, not local profile.'};(O/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2));print(pd.DataFrame(plans).query('budget==20').to_string(index=False));print(pd.DataFrame(regional).query("objective=='vertical' and method=='regional_functional5'")[['region','endpoint_gain','species']].to_string(index=False));print(pd.DataFrame(stability).to_string(index=False))
