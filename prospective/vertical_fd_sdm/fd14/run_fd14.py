"""FD14 strict hierarchical and cross-species context calibration. Frozen protocol 83a836ccf29d4a8c95c28f3a49a838cbb92f9889."""
import hashlib,io,zipfile,json,sys,itertools
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
DATA=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
PINS={'fd12-source-intake.zip':'30f7523c5ecc41ac00ef92155a696c88c3e120608133b5a282d5887a06cc50c5','bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4'}
checks=0; maxerr=0.
def close(a,b,tol=1e-10):
 global checks,maxerr
 a=np.asarray(a,float);b=np.asarray(b,float);assert a.shape==b.shape; e=float(np.max(np.abs(a-b))) if a.size else 0.;assert e<tol,(e,a,b);checks+=a.size;maxerr=max(maxerr,e)
def az(name):
 p=DATA/name
 with p.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==PINS[name],name
 z=zipfile.ZipFile(p);assert z.testzip() is None;return z
norm=lambda s:s.str.strip().str.lower().str.replace(r'\s+','_',regex=True)
z=az('fd12-source-intake.zip');z2=az('bat_vertical_fd_FD2.zip');za=az('global-acoustic-traits-329.zip')
for f in json.loads(z.read('receipt.json'))['records']:
 b=z.read('raw/'+f['file']);assert len(b)==f['bytes'] and hashlib.md5(b).hexdigest()==f['md5'] and hashlib.sha256(b).hexdigest()==f['sha256']
b=z2.read('results/relative_profiles_and_fd.npz');assert hashlib.sha256(b).hexdigest()=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf';a=np.load(io.BytesIO(b),allow_pickle=False);names=a['species'].tolist();q=a['q'];scenarios=a['scenario_names'].tolist();assert len(names)==245
ac=pd.read_csv(za.open('candidate_table.csv'));ac['species']=norm(ac.Species);acnames=set(ac.species)
a1=zipfile.ZipFile(io.BytesIO(z.read('raw/alberdi_publisher__41467_2020_14961_MOESM4_ESM.zip')));assert a1.testzip() is None
m=pd.read_csv(a1.open('sample.info.csv')).set_index('Sample');assert m.index.is_unique;m['species']=norm(m.Species);m['site']=m.Site;m['context']=m.Region
raw={p:pd.read_csv(a1.open(p+'.taxonomy.TSS.tsv'),sep='\t',index_col=0) for p in ['epp','zeale']};shared=sorted(set(raw['epp'].columns[:-7])&set(raw['zeale'].columns[:-7]));assert len(shared)==263
V={};
for p,d in raw.items():
 assert d.index.is_unique and d.Phylum.eq('Arthropoda').all();assert d[shared].notna().all().all() and d[shared].ge(0).all().all();close(d[shared].sum().to_numpy(),np.ones(len(shared)))
 order=d.Order.notna()&d.Order.ne('');v=d.loc[order,shared].gt(0).groupby(d.Order[order]).sum().gt(0).astype(float).T;v=v.loc[v.sum(1)>0];v=v.div(v.sum(1),axis=0);V[p]=v
common=sorted(set(V['epp'].index)&set(V['zeale'].index));m=m.loc[common];V={p:v.loc[common] for p,v in V.items()};assert len(common)==263
u=pd.read_csv(z.open('raw/andriollo__Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv'),sep=';');u=u[u.Dataset.eq('PooledStool')&u.Diet.eq('Yes')].copy();assert u.Order.notna().all() and u.Size.gt(0).all();u['species']='plecotus_'+u.Bat_species;u['site']=u.Colony;u['context']=u.Season;mp=u[['Sample_name','species','site','context']].drop_duplicates().set_index('Sample_name');assert mp.index.is_unique and len(mp)==96;vp=u.groupby(['Sample_name','Order']).size().unstack(fill_value=0).gt(0).astype(float);vp=vp.div(vp.sum(1),axis=0);vp=vp.loc[mp.index]
for v in [*V.values(),vp]:close(v.sum(1).to_numpy(),np.ones(len(v)))
# Cache profiles on groups, never use target counts in training or shrinkage.
from functools import lru_cache
GRID=np.array([0.,.25,.5,.75,1.])

def aggregate(g,cols,split):
    if split in ('site','colony'): return g.groupby('site')[cols].mean()
    return g.groupby(['context','site'])[cols].mean().groupby('context').mean()

def score(obs,pred,ys):
    assert np.isfinite(pred).all() and (pred>=0).all()
    close(np.array([obs.sum(),pred.sum()]),np.ones(2))
    h=float(1-np.sqrt(obs*pred).sum());h=max(h,0.)
    close([h],[.5*np.square(np.sqrt(obs)-np.sqrt(pred)).sum()])
    return h,float(np.abs(obs-pred).sum()/2),float(np.mean(.5*np.square(np.sqrt(ys)-np.sqrt(pred)).sum(1)))

def put(rec,key,obs,pred,ys):
    for metric,vv in zip(('H2','TV','sample_H2'),score(obs,pred,ys)):rec[key+'_'+metric]=vv

# All rows in a single site/context group have the same role. Use group means for fit.
def fit_dataset(source,primer,meta,v,split,min_test,min_train,min_sites):
    meta=meta.copy();meta['i']=np.arange(len(meta));Y=v.loc[meta.index].to_numpy();n=len(meta)
    groups=[]
    for (site,context,species),g in meta.groupby(['site','context','species'],sort=True):
        ii=g.i.to_numpy();groups.append(dict(site=site,context=context,species=species,i=ii,n=len(ii),y=Y[ii].mean(0)))
    G=len(groups);allg=tuple(range(G));gs=np.array([x['species'] for x in groups]);gt=np.array([x['site'] for x in groups]);gc=np.array([x['context'] for x in groups]);gn=np.array([x['n'] for x in groups]);gy=np.stack([x['y'] for x in groups]);
    def allowed(ids,j):
        ids=np.array(ids,dtype=int);g=groups[j];site=g['site'];ctx=g['context']
        if split in ('site','colony'): mask=gt[ids]!=site
        elif split=='region':
            # Inner fold purge uses only groups admitted to its parent training dataset.
            purge=np.unique(gt[ids][gc[ids]==ctx]);mask=(gc[ids]!=ctx)&(~np.isin(gt[ids],purge))
        elif split=='season_colony':mask=(gc[ids]!=ctx)&(gt[ids]!=site)
        else:raise ValueError(split)
        out=tuple(ids[mask]);assert j not in out and not np.any(gt[list(out)]==site)
        if split in ('region','season_colony'):assert not np.any(gc[list(out)]==ctx)
        return out
    @lru_cache(None)
    def prof(ids):
        ids=np.array(ids,dtype=int);P={};ns={}
        for sp in sorted(set(gs[ids])):
            sidx=ids[gs[ids]==sp];nn=int(gn[sidx].sum());
            if nn<min_train or len(set(gt[sidx]))<min_sites:continue
            P[sp]=gy[sidx].mean(0);ns[sp]=nn
        return P,ns
    def bases(ids,j):
        P,ns=prof(ids);s=gs[j]
        if s not in P or len(P)<2:return None
        return np.mean(list(P.values()),axis=0),P[s],P,ns
    @lru_cache(None)
    def shrink(ids):
        rr=[]
        for k in ids:
            if gn[k]<min_test:continue
            it=allowed(ids,k);assert set(it)<=set(ids) and k not in it
            b=bases(it,k)
            if b is None:continue
            N,S,_,_=b;pp=(1-GRID[:,None])*N+GRID[:,None]*S
            loss=.5*np.square(np.sqrt(pp)-np.sqrt(gy[k])).sum(1)
            rr.append(dict(site=gt[k],context=gc[k],**{str(i):x for i,x in enumerate(loss)}))
        if not rr:return .5,0,0,None
        f=aggregate(pd.DataFrame(rr),[str(i) for i in range(5)],split);m=f.mean().to_numpy();j=int(np.argmin(m+np.arange(5)*1e-14));return (float(GRID[j]) if len(f)>=2 else .5),len(f),len(rr),m.tolist()
    strict=[];cal=[];att={'source':source,'primer':primer,'split':split,'min_test':min_test,'min_train':min_train,'groups':G,'too_few_test':0,'too_few_train':0,'strict':0,'calibrated':0}
    for j,g in enumerate(groups):
        if gn[j]<min_test:att['too_few_test']+=1;continue
        it=allowed(allg,j);b=bases(it,j)
        if b is None:att['too_few_train']+=1;continue
        N,S,P,ns=b;aa,nfold,ninner,loss=shrink(it);H=(1-aa)*N+aa*S
        rec=dict(source=source,primer=primer,split=split,min_test=min_test,min_train=min_train,site=gt[j],context=gc[j],species=gs[j],test_samples=int(gn[j]),train_samples_species=ns[gs[j]],train_species=len(P),shrink=aa,inner_folds=nfold,inner_groups=ninner)
        yy=gy[j];ys=Y[g['i']]
        for k,p in [('N',N),('S',S),('M',(N+S)/2),('H',H)]:put(rec,k,yy,p,ys)
        strict.append(rec);att['strict']+=1
        if split=='region':mask=gc==gc[j]
        elif split=='season_colony':mask=(gc==gc[j])&(gt!=gt[j])
        else:mask=gt==gt[j]
        mask=mask&(gs!=gs[j]);ss=np.flatnonzero(mask);assert j not in ss and not set(it)&set(ss)
        for sentinel_min in (3,5,10):
            sentinel={};nss={}
            for sp in sorted(set(gs[ss])&set(P)):
                ix=ss[gs[ss]==sp]
                if gn[ix].sum()<sentinel_min:continue
                sentinel[sp]=gy[ix].mean(0);nss[sp]=int(gn[ix].sum())
            if len(sentinel)<2:continue
            assert gs[j] not in sentinel
            rr=np.stack([np.sqrt(x)-np.sqrt((1-aa)*N+aa*P[sp]) for sp,x in sentinel.items()]);r=rr.mean(0);K=np.mean(list(sentinel.values()),axis=0);B=(K+H)/2
            cp=dict(rec,sentinel_min=sentinel_min,sentinel_species=len(sentinel),sentinel_samples=sum(nss.values()),sentinels=';'.join(sentinel),fallback=False)
            for k,p in [('K',K),('B',B)]:put(cp,k,yy,p,ys)
            for label,lam in [('C',1.),('C_half',.5)]:
                h=np.square(np.maximum(np.sqrt(H)+lam*r,0.));z=h.sum()
                if z<=0:pred=H;cp['fallback']=True
                else:pred=h/z
                put(cp,label,yy,pred,ys)
                # Alternate direct loop audit of the calibration transformation on every fold.
                rr2=np.array([sum(np.sqrt(sentinel[s][i])-np.sqrt(((1-aa)*N+aa*P[s])[i]) for s in sentinel)/len(sentinel) for i in range(len(H))]);close(rr2,r)
            cal.append(cp)
            if sentinel_min==5:att['calibrated']+=1
    return strict,cal,att

R=[];C=[];A=[]
for source,primer,meta,v,splits,min_sites in [('Alberdi','epp',m,V['epp'],['region','site'],2),('Alberdi','zeale',m,V['zeale'],['region','site'],2),('Andriollo','pooled',mp,vp,['season_colony','colony'],1)]:
    for split in splits:
        for nt,nr in [(3,5),(1,5),(5,5),(3,3)]:
            r,c,a=fit_dataset(source,primer,meta,v,split,nt,nr,min_sites);R+=r;C+=c;A.append(a)
R=pd.DataFrame(R);C=pd.DataFrame(C);pd.DataFrame(A).to_csv(OUT/'support.csv',index=False)
R.to_csv(OUT/'strict_group_scores.csv',index=False);C.to_csv(OUT/'calibrated_group_scores.csv',index=False)
keys=['source','primer','split','min_test','min_train'];
def summary(R,cal=False):
    if R.empty:return pd.DataFrame(),pd.DataFrame()
    kk=keys+(['sentinel_min'] if cal else []);summary=[];foldrows=[]
    for k,g in R.groupby(kk):
        a=dict(zip(kk,k));cols=[s for s in g if s.endswith(('_H2','_TV'))];f=aggregate(g,cols,a['split']);values=f.mean().to_dict();rec=dict(**a,groups=len(g),species=g.species.nunique(),sites=g.site.nunique(),folds=len(f),test_samples=int(g.test_samples.sum()),**values)
        for name in (['C','C_half','K','B'] if cal else ['H','S','M']):
            base='H' if cal else 'N';rec[name+'_gain']=values[base+'_H2']-values[name+'_H2'];rec[name+'_relative_gain']=rec[name+'_gain']/values[base+'_H2'];rec[name+'_positive_folds']=int((f[base+'_H2']>f[name+'_H2']).sum())
        if cal:
            rec.update(C_vs_B=values['B_H2']-values['C_H2'],C_vs_K=values['K_H2']-values['C_H2'],mean_sentinels=float(g.sentinel_species.mean()),fallbacks=int(g.fallback.sum()))
        else:
            rec.update(H_vs_M=values['M_H2']-values['H_H2'],mean_shrink=float(g.shrink.mean()),fallbacks=int((g.inner_folds<2).sum()))
        summary.append(rec)
        for idx,row in f.iterrows():foldrows.append(dict(**a,fold=idx,**row.to_dict()))
    return pd.DataFrame(summary),pd.DataFrame(foldrows)
S,F=summary(R);T,FC=summary(C,True)
S.to_csv(OUT/'strict_summary.csv',index=False);T.to_csv(OUT/'calibrated_summary.csv',index=False);F.to_csv(OUT/'strict_folds.csv',index=False);FC.to_csv(OUT/'calibrated_folds.csv',index=False)
# FD13 replay of all matching primary and sensitivity aggregates, not just headline values.
old=ROOT.parent/'fd13/results/summary.csv'
if old.exists():prior=pd.read_csv(old)
else:
    with zipfile.ZipFile(DATA/'bat_vertical_fd_FD13.zip') as zold:prior=pd.read_csv(zold.open('results/summary.csv'))
pp=S.merge(prior,on=keys,validate='one_to_one',suffixes=('_new','_old'));assert len(pp)==len(S)==len(prior)
for col in ['groups','species','sites','folds','test_samples','N_H2','S_H2','M_H2','N_TV','S_TV','M_TV','N_sample_H2','S_sample_H2','M_sample_H2']:close(pp[col+'_new'].to_numpy(),pp[col+'_old'].to_numpy())
primary=S.query('min_test==3 and min_train==5');pcal=T.query('min_test==3 and min_train==5 and sentinel_min==5');
print('STRICT PRIMARY\n',primary[keys+['groups','folds','N_H2','S_H2','M_H2','H_H2','H_relative_gain','H_vs_M','mean_shrink','fallbacks']].to_string(index=False));print('CALIBRATION PRIMARY\n',pcal[keys+['groups','folds','H_H2','K_H2','B_H2','C_H2','C_half_H2','C_relative_gain','C_vs_B','C_vs_K','C_positive_folds','mean_sentinels']].to_string(index=False))
main=S[S.split.isin(['region','season_colony'])];mainc=T[T.split.isin(['region','season_colony'])];strict_gate=bool((main.H_gain>0).all() and (main.H_vs_M>0).all() and (main.folds>=3).all());pc=pcal[pcal.split.isin(['region','season_colony'])];cal_gate=bool(len(pc)==3 and (pc.C_gain>0).all() and (pc.C_vs_B>0).all() and (pc.C_positive_folds/pc.folds>=2/3).all() and (pc.folds>=3).all());
receipt={'status':'COMPLETE_CONTEXT_PREDICTION_DIAGNOSTIC_NO_ATLAS_PROMOTION','protocol':'83a836ccf29d4a8c95c28f3a49a838cbb92f9889','source_pins':PINS,'checks':checks,'max_error':maxerr,'strict_gate':strict_gate,'conditional_gate_primary':cal_gate,'strict_primary':primary.to_dict('records'),'calibrated_primary':pcal.to_dict('records'),'strict_groups_all_settings':len(R),'calibrated_groups_all_settings':len(C),'limits':['FD13 same source cohorts','No independent prey abundance or geographic covariates','C uses held-context other-species diets; not strict transfer or actual prey availability','No height model refit or geographic atlas update']}
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print('CHECKS',checks,'MAX',maxerr,'GATES',strict_gate,cal_gate)
