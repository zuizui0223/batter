"""Exact prey-trait diet portfolios, grouped crossfit, independent source check, local bridge.
Run from repository root: python .../run.py --sources ../artifacts/prey_traits_v1
Requires pandas, numpy, scipy, openpyxl, rdata (optional for stratum coverage).
"""
from pathlib import Path
import argparse,hashlib,io,itertools,json,re,warnings,zipfile
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
ap=argparse.ArgumentParser();ap.add_argument('--sources',type=Path,required=True);ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
a=ap.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=True)
src=Path('database/tables'); receipts=[]; summary={}
def save(df,name): df.to_csv(out/name,index=False,float_format='%.12g')
def exact(x):
    if pd.isna(x):return None
    x=str(x).strip().lower()
    return x if re.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+',x) and x.split()[1] not in {'sp','spp','indet','unknown','cf','aff'} else None
def pin(p):
    receipts.append({'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size})
def table(z,n,**kw): return pd.read_csv(io.BytesIO(z.read(n)),**kw)
def source(n):p=a.sources/n;pin(p);return p
# Logghe expert/compiled arthropod traits; order-relative scales from complete source, not diet subset.
with zipfile.ZipFile(source('logghe_dwca.zip')) as z:
    tax=table(z,'taxon.txt',sep='\t',dtype={'id':str})
    meas=table(z,'measurementorfacts.txt',sep='\t',dtype={'id':str})
    desc=table(z,'description.txt',sep='\t',dtype={'id':str})
    assert len(tax)==4874 and tax.id.is_unique and tax.taxonRank.eq('species').all()
tax['prey']=tax.scientificName.str.extract(r'^([A-Z][a-z-]+ [a-z][a-z-]+)')[0].map(exact)
assert tax.prey.notna().all() and tax.prey.is_unique
assert meas[meas.measurementType.eq('Body_size')].measurementUnit.eq('mm').all()
assert meas[meas.measurementType.eq('Dispersal_ability')].measurementUnit.eq('ratio within order').all()
m=meas[meas.measurementType.isin(['Body_size','Dispersal_ability'])].copy();m.measurementValue=pd.to_numeric(m.measurementValue,errors='coerce')
assert not m.duplicated(['id','measurementType']).any()
mt=m.pivot(index='id',columns='measurementType',values='measurementValue')
h=desc[desc.type.eq('Habitat_forest')].copy();assert h.id.is_unique and set(h.description.astype(str))=={'0','1'}
h['forest_raw']=pd.to_numeric(h.description)
logghe=tax[['id','prey','order','family']].merge(mt,left_on='id',right_index=True,validate='one_to_one').merge(h[['id','forest_raw']],on='id',how='left',validate='one_to_one')
assert logghe.Body_size.gt(0).all()
logghe['size_rank']=logghe.groupby('order').Body_size.transform(lambda x:(x.rank(method='average')-.5)/len(x))
logghe['dispersal_raw']=logghe.Dispersal_ability
logghe['forest_center']=logghe.forest_raw-logghe.groupby('order').forest_raw.transform('mean')
logghe['dispersal_center']=logghe.dispersal_raw-logghe.groupby('order').dispersal_raw.transform('mean')
logghe['size_center']=logghe.size_rank-.5
logghe['source']='Logghe2025'
# Disjoint metadata source for forewing length and recorded breeding habitat.
with zipfile.ZipFile(source('cook2024.zip')) as z:
    c=table(z,'data/ecological_traits_2024.csv',encoding='cp1252',header=[0,1])
assert len(c)==968
c.columns=[str(x[1]).strip() for x in c.columns]
cook=pd.DataFrame({'prey':c.scientific_name.map(exact),'family':c.family,'order':'Lepidoptera'})
for col in ['forewing_minimum','forewing_maximum']:
    cook[col]=pd.to_numeric(c[col],errors='coerce')
ok=(cook.forewing_minimum>0)&(cook.forewing_maximum>=cook.forewing_minimum)
cook['forewing_mid_mm']=((cook.forewing_minimum+cook.forewing_maximum)/2).where(ok)
cook['forewing_log']=np.log(cook.forewing_mid_mm)
# At least one explicit broad breeding habitat code; 0 here means woodland not listed, not ecological absence.
other=['2_heathland','3_moorland','4_grassland','5_wetlands','6a_sand_dunes','6b_saltmarsh','6c_rocky_coast','6d_coastal_shingle','7_montane_upland']
hab=c[['1. Woodland']+other].apply(pd.to_numeric,errors='coerce')
cook['woodland_listed']=np.where(hab.notna().any(axis=1),hab['1. Woodland'].eq(1).astype(float),np.nan)
cook=cook[cook.prey.notna()].copy()
assert cook.prey.is_unique
cook['source']='Cook2025'
summary['sources']={'logghe_species':len(logghe),'logghe_orders':logghe.order.nunique(),'logghe_size':int(logghe.size_center.notna().sum()),'logghe_forest':int(logghe.forest_center.notna().sum()),'logghe_dispersal':int(logghe.dispersal_center.notna().sum()),'cook_species':len(cook),'cook_forewing':int(cook.forewing_log.notna().sum()),'cook_woodland':int(cook.woodland_listed.notna().sum())}
# Canonical documented pest links; only explicitly European geography, verified alternative prey taxonomy.
for p in [src/'food_links.csv.gz',src/'traits.csv.gz',src/'species.csv.gz',Path('analysis/ct_segment_roles_v1/total_traits.csv'),Path('analysis/measured_resource_heights_v1/paired_bat_passes.csv'),Path('analysis/measured_resource_heights_v1/plot_order_counts.csv'),Path('analysis/measured_resource_heights_v1/trap_taxon_order_crosswalk.csv'),src/'resources.csv.gz']:pin(p)
food=pd.read_csv(src/'food_links.csv.gz')
eu={'Spain','Portugal','France','Germany','Finland','UK','Southern Europe','Italy','Sweden','Belgium','Czech Republic','Portugal and Germany','Latvia','Ireland','Netherlands','Denmark','Norway','Switzerland','Austria','Greece','Poland','Romania','Hungary','Slovenia','Slovakia','Croatia','Bulgaria','Estonia','Lithuania','Luxembourg','Iceland'}
diet=food[food.source.str.contains('BatPest',na=False)&food.country.isin(eu)].copy()
diet['prey']=diet.food.str.replace(r'\s*\([^()]+\)$','',regex=True).map(exact)
diet['original_order']=diet.food.str.extract(r'\(([^()]+)\)$')[0]
diet=diet.dropna(subset=['prey','accepted_key','study'])
diet=diet[['accepted_key','study','country','prey','original_order']].drop_duplicates()
assert len(diet)>0
denom=diet.groupby('accepted_key').prey.nunique().rename('all_exact_prey')
summary['europe_batpest']={'study_country_prey_rows':len(diet),'bats':diet.accepted_key.nunique(),'studies':diet.study.nunique(),'prey':diet.prey.nunique(),'countries':sorted(diet.country.unique())}
endpoints={'logghe':['size_center','forest_center','dispersal_center','size_rank','forest_raw','dispersal_raw'],
           'cook':['forewing_log','woodland_listed']}
def matches(links,table,kind,strict=True):
    m=links.merge(table,on='prey',how='inner',validate='many_to_one')
    m['order_conflict']=m.original_order.notna()&m.original_order.str.casefold().ne(m.order.str.casefold())
    if strict:m=m[~m.order_conflict].copy()
    m['trait_source']=kind
    return m
ml_all=matches(diet,logghe,'logghe',False);mc_all=matches(diet,cook,'cook',False)
summary['matches']={}
for k,m in [('logghe',ml_all),('cook',mc_all)]:
    summary['matches'][k]={'all_rows':len(m),'order_conflict':int(m.order_conflict.sum()),'strict_rows':int((~m.order_conflict).sum()),'strict_bats':m.loc[~m.order_conflict,'accepted_key'].nunique(),'strict_prey':m.loc[~m.order_conflict,'prey'].nunique()}
# Only matched source facts, no bulk license-restricted source archive.
keep=['accepted_key','study','country','prey','original_order','order','order_conflict','trait_source','Body_size','size_rank','size_center','forest_raw','forest_center','dispersal_raw','dispersal_center','forewing_mid_mm','forewing_log','woodland_listed']
join=pd.concat([ml_all,mc_all],ignore_index=True)
save(join.reindex(columns=keep),'matched_prey_audit.csv')
def profile(m,ep):
    use=m.dropna(subset=[ep]).drop_duplicates(['accepted_key','study','prey'])
    v=use.groupby(['accepted_key','study'])[ep].mean().groupby('accepted_key').mean().rename('value')
    count=use.groupby('accepted_key').agg(matched_prey=('prey','nunique'),matched_studies=('study','nunique'),matched_orders=('order','nunique')).join(v)
    return count.reset_index()
prof=[]
for kind,m in [('logghe',ml_all),('cook',mc_all)]:
    for ep in endpoints[kind]:
        for mode in ['strict','independent_order']:
            d=profile(m[~m.order_conflict] if mode=='strict' else m,ep).merge(denom,on='accepted_key')
            d['coverage']=d.matched_prey/d.all_exact_prey;d['endpoint']=ep;d['trait_source']=kind;d['mode']=mode
            prof.append(d)
profiles=pd.concat(prof,ignore_index=True);save(profiles,'bat_diet_profiles.csv')
summary['profile_coverage']=profiles.query("mode=='strict'").groupby('endpoint').agg(bats=('accepted_key','nunique'),min3=('matched_prey',lambda n:(n>=3).sum()),min5_2stud=('matched_prey',lambda n:0),median_coverage=('coverage','median')).drop(columns='min5_2stud').reset_index().to_dict('records')
# Taxonomy, digit and acoustic features; preserve all same-support comparisons.
traits=pd.read_csv(src/'traits.csv.gz').set_index('accepted_key'); taxbat=pd.read_csv(src/'species.csv.gz').set_index('accepted_key')[['family','genus']]
digit=pd.read_csv('analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')[['t3','t5']]
assert traits.index.is_unique and taxbat.index.is_unique and digit.index.is_unique
t=traits.join(digit).join(taxbat)
for n in ['mass_g','peak_frequency_khz','call_bandwidth_khz','aspect_ratio','wing_loading_N_m2','forearm_mm']:t[n]=np.log(t[n].where(t[n]>0))
base=['mass_g'];D3=['t3'];D5=['t5'];A=['peak_frequency_khz','call_bandwidth_khz'];G=['aspect_ratio','wing_loading_N_m2','forearm_mm']
joint=base+D3+D5+A
arms={'mean':[],'mass':base,'DIII':base+D3,'DV':base+D5,'digits':base+D3+D5,'acoustic':base+A,'DIII_acoustic':base+D3+A,'DV_acoustic':base+D5+A,'joint':joint}
extended={'mean':[],'mass':base,'geometry':base+G,'geometry_joint':joint+G,'geometry_DIII_acoustic':base+G+D3+A,'geometry_DV_acoustic':base+G+D5+A,'geometry_digits':base+G+D3+D5}
def fitpred(train,test,fs):
    y=train.value.to_numpy(float)
    if not fs:return np.full(len(test),y.mean())
    x=train[fs].to_numpy(float);q=test[fs].to_numpy(float);mu=x.mean(0);sd=x.std(0);sd[sd<1e-12]=1
    z=(x-mu)/sd;beta=np.linalg.solve(z.T@z+len(z)*np.eye(len(fs)),z.T@(y-y.mean()))
    return y.mean()+((q-mu)/sd)@beta
def model_support(ep,mode='strict',minprey=3,minstudy=1,features=joint):
    p=profiles[(profiles.endpoint==ep)&(profiles['mode']==mode)&(profiles.matched_prey>=minprey)&(profiles.matched_studies>=minstudy)]
    return p.set_index('accepted_key').join(t[features+['family','genus']]).dropna(subset=features+['family','genus','value'])
def cvfit(d,ep,tag,armdict,group):
    if d[group].nunique()<3 or len(d)<10:return []
    allr=[]
    for g in sorted(d[group].unique()):
        test=d[d[group]==g];tr=d[d[group]!=g]
        if len(tr)<10:continue
        for md,fs in armdict.items():
            pred=fitpred(tr,test,fs)
            for i,(k,row) in enumerate(test.iterrows()):
                allr.append({'endpoint':ep,'cohort':tag,'group':group,'held':g,'bat':k,'train_n':len(tr),'model':md,'actual':row.value,'prediction':pred[i],'sqerr':(pred[i]-row.value)**2,'matched_prey':row.matched_prey,'matched_studies':row.matched_studies,'coverage':row.coverage})
    return allr
preds=[];cohort_rows=[]
for ep in [v for vs in endpoints.values() for v in vs]:
    for mode,low,stud,tag in [('strict',3,1,'primary'),('strict',5,2,'min5_2studies'),('independent_order',3,1,'corrected_order_sensitivity')]:
        d=model_support(ep,mode,low,stud,joint)
        cohort_rows.append({'endpoint':ep,'cohort':tag,'n':len(d),'genera':d.genus.nunique(),'families':d.family.nunique(),'median_coverage':d.coverage.median()})
        for group in ['genus','family']:
            preds.extend(cvfit(d,ep,tag,arms,group))
    d=model_support(ep,'strict',3,1,joint+G)
    cohort_rows.append({'endpoint':ep,'cohort':'geometry_complete','n':len(d),'genera':d.genus.nunique(),'families':d.family.nunique(),'median_coverage':d.coverage.median()})
    for group in ['genus','family']:preds.extend(cvfit(d,ep,'geometry_complete',extended,group))
    # Block-specific larger samples, not direct cross-block comparison.
    for name,fs in [('digits_complete',base+D3+D5),('acoustic_complete',base+A)]:
        ma={m:v for m,v in arms.items() if set(v).issubset(fs)}
        d=model_support(ep,'strict',3,1,fs);cohort_rows.append({'endpoint':ep,'cohort':name,'n':len(d),'genera':d.genus.nunique(),'families':d.family.nunique(),'median_coverage':d.coverage.median()})
        for group in ['genus','family']:preds.extend(cvfit(d,ep,name,ma,group))
save(pd.DataFrame(cohort_rows),'model_cohorts.csv')
P=pd.DataFrame(preds);assert len(P)>0;save(P,'trait_predictions.csv')
scores=P.groupby(['endpoint','cohort','group','model']).agg(n=('bat','nunique'),groups=('held','nunique'),mse=('sqerr','mean')).reset_index();save(scores,'trait_scores.csv')
comparisons=[('mean','mass'),('mean','joint'),('mass','joint'),('mass','DIII'),('mass','DV'),('mass','digits'),('mass','acoustic'),('DV_acoustic','joint'),('DIII_acoustic','joint'),('digits','joint'),('DV','digits'),('DIII','digits'),('geometry','geometry_joint'),('geometry_DIII_acoustic','geometry_joint'),('geometry_DV_acoustic','geometry_joint'),('geometry_digits','geometry_joint')]
gains=[]
for (ep,co,gr),v in P.groupby(['endpoint','cohort','group']):
    p=v.pivot(index=['bat','held'],columns='model',values='sqerr').reset_index()
    for b,m in comparisons:
        if b not in p or m not in p:continue
        g=p[b]-p[m];gg=p.assign(g=g).groupby('held').g.mean();loo=(gg.sum()-gg)/(len(gg)-1)
        gains.append({'endpoint':ep,'cohort':co,'group':gr,'base':b,'test':m,'species':len(g),'groups':len(gg),'mse_gain':g.mean(),'group_equal_gain':gg.mean(),'group_wins':int((gg>0).sum()),'delete_group_min':loo.min(),'delete_group_max':loo.max()})
save(pd.DataFrame(gains),'trait_gains.csv')
# Original independent molecular consumption links, dedup marker and sample; not raw sequence read quantities.
external=[]
p=source('plecotus_raw.csv');f=pd.read_csv(p,sep=';',low_memory=False)
assert set(f.Diet.dropna().unique())=={'Yes','No'}
f=f[f.Diet.eq('Yes')&f.Bat_species.isin(['auritus','austriacus','macrobullaris'])].copy();f['prey']=f.ID_MOTU.map(exact);f['accepted_key']='plecotus_'+f.Bat_species.astype(str).str.lower();f['original_order']=f.Order
f['sample']=f.Dataset.astype(str)+'|'+f.Colony.astype(str)+'|'+f.Sample_name.astype(str);f['study']='Andriollo2021_Plecotus';f['country']='not specified in raw source'
a1=f.dropna(subset=['prey'])[['accepted_key','study','country','prey','original_order','sample']].drop_duplicates();external.append(a1)
p=source('nyctalus_prey.xlsx');f=pd.read_excel(p);samples=[c for c in f if str(c).startswith('KF01-')];assert len(samples)==9 and f[samples].ge(0).all().all()
f['prey']=f.Species.map(exact);f['accepted_key']='nyctalus_leisleri';f['original_order']=f.Order;f['study']='Bourlat2023_Nyctalus';f['country']='Germany'
n=f.dropna(subset=['prey']).melt(id_vars=['accepted_key','study','country','prey','original_order'],value_vars=samples,var_name='sample',value_name='reads')
n=n[n.reads.gt(0)].drop(columns='reads').drop_duplicates();external.append(n)
ext=pd.concat(external,ignore_index=True);save(ext,'independent_sample_prey_links.csv')
summary['external_raw']=ext.groupby('study').agg(sample_species_prey=('prey','size'),bats=('accepted_key','nunique'),prey=('prey','nunique'),samples=('sample','nunique')).reset_index().to_dict('records')
extprof=[]
for kind,tab in [('logghe',logghe),('cook',cook)]:
    m=matches(ext,tab,kind,True)
    den=ext.groupby('accepted_key').prey.nunique().rename('all_exact_prey')
    for ep in endpoints[kind]:
        pr=profile(m,ep).merge(den,on='accepted_key');pr['coverage']=pr.matched_prey/pr.all_exact_prey;pr['endpoint']=ep;extprof.append(pr)
E=pd.concat(extprof,ignore_index=True);save(E,'independent_diet_profiles.csv')
# External prediction, training only primary BatPest and exclude entire focal genus.
ex=[]
for ep,e in E.groupby('endpoint'):
    tr=model_support(ep,'strict',3,1,joint)
    for _,r in e[e.matched_prey>=3].iterrows():
        k=r.accepted_key
        if k not in t.index or t.loc[k,joint+['genus']].isna().any():continue
        train=tr[tr.genus!=t.loc[k,'genus']]
        if len(train)<10:continue
        q=t.loc[[k]]
        prior=profiles.query("mode=='strict' and endpoint==@ep and accepted_key==@k and matched_prey>=3")
        for model,fs in arms.items():
            pp=fitpred(train,q,fs)[0]
            ex.append({'endpoint':ep,'bat':k,'held_genus':q.genus.item(),'n_train':len(train),'model':model,'observed':r.value,'predicted':pp,'sqerr':(r.value-pp)**2,'matched_prey':r.matched_prey,'batpest_observed':prior.value.iloc[0] if len(prior) else np.nan})
save(pd.DataFrame(ex),'independent_predictions.csv')
# Categorical source stratum coverage; no invented numeric heights.
try:
    import rdata
    with warnings.catch_warnings():
        warnings.simplefilter('ignore'); gs=rdata.read_rda(source('gossner.rda'))['arthropodtraits']
    assert len(gs)==1230
    gs['prey']=gs.SpeciesID.map(exact);gs=gs[gs.prey.notna()].copy()
    assert gs.prey.is_unique
    gr=gs[['prey','Order','Stratum_use_short']].rename(columns={'Order':'order'})
    m=matches(diet,gr,'gossner',True)
    # preserve category labels as originally coded.
    save(m[['accepted_key','study','prey','order','Stratum_use_short']],'gossner_stratum_matches.csv')
    mm=matches(ext,gr,'gossner',True)
    z=m.groupby('accepted_key').prey.nunique();summary['gossner']={'source_species':len(gs),'matched_bats':len(z),'matched_prey':m.prey.nunique(),'bats_ge3':int((z>=3).sum()),'external_matched_prey':mm.prey.nunique(),'external_matched_bats':mm.accepted_key.nunique(),'stratum_codes':sorted(m.Stratum_use_short.dropna().unique().tolist())}
except ImportError: summary['gossner']={'status':'rdata dependency unavailable; no source analysis'}
# Local matched trait-resource bridge in original 20 plot survey.
loc=pd.read_csv(src/'resources.csv.gz');loc=loc[loc.site.eq('Apennines')&loc.kind.eq('insects in traps')].copy();loc['prey']=loc.taxon.map(exact)
assert len(loc)==920 and loc.value.sum()==1123
l=loc.merge(logghe[['prey','order','size_rank']],on='prey',how='left',validate='many_to_one')
l['matched']=l.size_rank.notna()
coverage=l.groupby(['plot','layer']).agg(total=('value','sum'),matched=('value',lambda x:x[l.loc[x.index,'matched']].sum()),n_taxa=('taxon','size')).reset_index();coverage['fraction']=coverage.matched/coverage.total.replace(0,np.nan);save(coverage,'local_resource_coverage.csv')
summary['local']={'trap_rows':len(l),'matched_prey':l[l.matched].prey.nunique(),'all_prey':l.taxon.nunique(),'matched_individuals':int(l[l.matched].value.sum()),'all_individuals':int(l.value.sum()),'per_layer':l.groupby('layer').apply(lambda z: {'total':int(z.value.sum()),'matched':int(z[z.matched].value.sum())},include_groups=False).to_dict()}
pool=l[l.matched].copy()
passdata=pd.read_csv('analysis/measured_resource_heights_v1/paired_bat_passes.csv');op=pd.read_csv('analysis/measured_resource_heights_v1/plot_order_counts.csv').set_index(['Plot','Stratum'])
# Source acoustic exact names; canonical name replacement only where verified.
alias={'eptesicus_serotinus':'cnephaeus_serotinus'}
passdata['key']=passdata.key.replace(alias)
passdata=passdata[passdata.exact&(passdata.n>0)&(passdata.positive_plots>=3)].copy()
primary=profiles.query("endpoint=='size_rank' and mode=='strict' and matched_prey>=3").set_index('accepted_key').value
extern=E.query("endpoint=='size_rank' and matched_prey>=3").set_index('accepted_key').value
train=model_support('size_rank','strict',3,1,joint)
localdict={}
for k in sorted(passdata.key.unique()):
    if k not in t.index or t.loc[k,joint+['genus']].isna().any():continue
    if k not in primary and k not in extern:continue
    train_k=train[train.genus!=t.loc[k,'genus']]
    if len(train_k)<10:continue
    q=t.loc[[k]]
    localdict[k]={'observed':float(primary[k] if k in primary else extern[k]),'source':'BatPest' if k in primary else 'independent','mean':float(fitpred(train_k,q,[])[0]),'mass':float(fitpred(train_k,q,base)[0]),'joint':float(fitpred(train_k,q,joint)[0]),'train_n':len(train_k)}
save(pd.DataFrame([dict(bat=k,**v) for k,v in localdict.items()]),'local_diet_targets.csv')
d=passdata[passdata.key.isin(localdict)].reset_index(drop=True)
summary['local'].update({'taxa':sorted(localdict),'plot_species_rows':len(d),'plots':d.Plot.nunique(),'passes':int(d.n.sum())})
if len(localdict)>=3:
    d['y']=d.canopy/d.n
    d['openness']=[op.loc[(p,'canopy'),'Clear_canopy_%']-op.loc[(p,'ground'),'Clear_canopy_%'] for p in d.Plot]
    def contrast(p,k,md,eps=.5):
        x=pool[pool['plot'].eq(p)]
        value=x.value.to_numpy(float)
        if md=='uniform':weight=np.ones(len(x))
        else:weight=np.exp(-.5*((x.size_rank.to_numpy()-np.clip(localdict[k][md],0,1))/.25)**2)
        y=value*weight
        return np.log((y[x.layer.eq('canopy')].sum()+eps)/(y[x.layer.eq('ground')].sum()+eps))
    d['total']=[contrast(p,k,'uniform') for p,k in zip(d.Plot,d.key)]
    for md in ['observed','mean','mass','joint']:d[md]=[contrast(p,k,md) for p,k in zip(d.Plot,d.key)]
    # Equal species plot score, held entire plot; prior source nominal effort only.
    def localcv(features):
        y=d.y.to_numpy();baseX=pd.get_dummies(d.key,dtype=float).to_numpy();Xc=d[features].to_numpy()
        pp=np.full(len(d),np.nan)
        for p in sorted(d.Plot.unique()):
            te=d.Plot.eq(p).to_numpy();tr=~te
            assert set(d.key[te]).issubset(set(d.key[tr]))
            mu=Xc[tr].mean(0);sd=Xc[tr].std(0);sd[sd<1e-12]=1
            X=np.column_stack([np.ones(len(d)),baseX,(Xc-mu)/sd]);xt=X[tr];yt=y[tr]
            pen=np.ones(X.shape[1]);pen[0]=0
            def f(b):
                lin=xt@b
                return np.mean(np.logaddexp(0,lin)-yt*lin)+.05/2*np.sum(pen*b*b),xt.T@(expit(lin)-yt)/len(yt)+.05*pen*b
            opt=minimize(f,np.zeros(X.shape[1]),method='L-BFGS-B',jac=True,options={'ftol':1e-12,'gtol':1e-8});assert opt.success
            pp[te]=expit(X[te]@opt.x)
        return pp
    localpred=[]
    models={'structure':['openness'],'total':['openness','total'],**{md:['openness','total',md] for md in ['observed','mean','mass','joint']}}
    for md,fs in models.items():
        pp=localcv(fs);v=d[['Plot','key','n','canopy','ground','y']].copy();v['model']=md;v['prediction']=pp;v['loss']=-v.y*np.log(pp)-(1-v.y)*np.log1p(-pp);localpred.append(v)
    pr=pd.concat(localpred,ignore_index=True);save(pr,'local_predictions.csv')
    s=pr.groupby(['model','Plot']).loss.mean().unstack(0);save(s.reset_index(),'local_plot_scores.csv')
    result=[]
    for b,m in [('structure','total'),('total','observed'),('total','joint'),('mean','joint'),('mass','joint'),('total','mean'),('total','mass')]:
        g=s[b]-s[m];loo=(g.sum()-g)/(len(g)-1)
        result.append({'base':b,'test':m,'plots':len(g),'mean_gain':g.mean(),'wins':int((g>0).sum()),'delete_plot_min':loo.min(),'delete_plot_max':loo.max()})
    save(pd.DataFrame(result),'local_gains.csv');summary['local']['losses']=s.mean().to_dict()
# source supplementary cannot resolve new plot x layer records.
if (a.sources/'scherrer_supp.docx').exists():pin(a.sources/'scherrer_supp.docx')
# Network acquisition receipts: document unsuccessful attempts without claiming acquisition.
for p in sorted(a.sources.glob('receipts*.json')):pin(p)
save(pd.DataFrame(receipts),'input_receipts.csv')
(out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
print(json.dumps(summary,indent=2,default=lambda x:x.item() if hasattr(x,'item') else str(x)))
