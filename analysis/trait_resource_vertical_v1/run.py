"""Exploratory matched-cohort resource type and vertical capture prediction."""
from pathlib import Path
import hashlib, json, math
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

O=Path(__file__).resolve().parent
R=O.parents[1]
PARENT='a051bacaa3eba007f0b15fbd42bcb9b869d85210'
inputs=[]
def read(p):
    f=R/p; inputs.append((p,hashlib.sha256(f.read_bytes()).hexdigest(),
                           hashlib.sha1(('blob '+str(f.stat().st_size)+'\0').encode()+f.read_bytes()).hexdigest()))
    return pd.read_csv(f,low_memory=False)
T=read('database/tables/traits.csv.gz').set_index('accepted_key')
S=read('database/tables/species.csv.gz').set_index('accepted_key')
F=read('database/tables/food_links.csv.gz')
D=read('analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')
A=read('analysis/rare_capture_digit_roles_v1/eligible_pairs.csv.gz')
E=read('analysis/gedi_layer_gap_v1/environment.csv').query("support=='primary' and eligible==True").set_index('forest')
C=read('analysis/voice_bone_v1/joint_open/hypotheses/climate.csv').set_index('forest')
L=read('database/tables/layer_records.csv.gz')
Rsrc=read('database/tables/resources.csv.gz')
Ovr=read('analysis/trait_completion_v1/trait_overlay.csv')
assert not any(x.index.duplicated().any() for x in (T,S,D,E,C))
U=T[['mass_g','peak_frequency_khz','call_bandwidth_khz','foraging_group']].rename(columns={'mass_g':'mass','peak_frequency_khz':'peak','call_bandwidth_khz':'band','foraging_group':'guild'}).join(S[['family','genus']]).join(D[['t3','t5']])
for r in Ovr.query("tier=='direct' and status=='filled'").itertuples():
    if r.key in U.index and r.trait in ['peak','band'] and pd.isna(U.at[r.key,r.trait]):
        U.at[r.key,r.trait]=r.value
for k in ['mass','peak','band']:U[k]=np.log(U[k].where(U[k]>0))
U=U.query("family=='Phyllostomidae' and guild=='fruit'").copy()
U.index.name='key'
# Preserve link presence, not raw row counts; no false negatives for unobserved foods.
F['label']=F.food.fillna('').str.lower().str.strip().str.replace('_',' ',regex=False).str.replace(r'\s+',' ',regex=True)
F['valid']=F.label.str.fullmatch(r'[a-z]+ [a-z][a-z-]+')&~F.label.str.endswith((' sp',' spp',' indet',' unidentified',' unknown',' cf',' aff'))
F=F[F.valid & (F['count'].isna()|F['count'].gt(0))].copy()
F=F[F.food_kind.isin(['plant','plant, fruit','plant, seed']) & F.study.notna() & F.accepted_key.notna()]
F['study']=F.study.str.lower().str.strip();F['locality']=F.locality.fillna('').str.lower().str.strip()
F=F[F.study.ne('')&~F.study.str.contains('regional_link_channels',regex=False)]
n=F[F.source.eq('NeoBat interactions')&F.growth_form.isin(['Tree','Shrub'])].copy()
label_sets=n.groupby('label').growth_form.agg(lambda x:'|'.join(sorted(set(x))))
consistent=label_sets[label_sets.isin(['Tree','Shrub'])]
lookup=consistent.map({'Tree':1.,'Shrub':0.})
n=n[n.label.isin(lookup.index)]
n['tree']=n.label.map(lookup)
# Exact labels from NeoBat are applied to other sources; source independence not assumed.
other=F[~F.source.fillna('').str.contains('NeoBat',case=False,regex=False)&F.label.isin(lookup.index)&F.locality.ne('')].copy()
other['tree']=other.label.map(lookup)
def aggregate(x,channel):
    ids=['accepted_key','study']+(['locality'] if channel=='other' else [])
    v=x[x.accepted_key.isin(U.index)].drop_duplicates(ids+['label']).copy()
    group=v.groupby(ids,dropna=False).tree.mean().rename('study_tree').reset_index()
    q=group.groupby('accepted_key').study_tree.agg(['mean','size']).rename(columns={'mean':'tree','size':'contexts'})
    q=q.join(v.groupby('accepted_key').agg(links=('label','size'),studies=('study','nunique'),plants=('label','nunique')))
    q['eligible']=(q.links>=5)&(q.studies>=2)
    q['channel']=channel
    return q.rename_axis('key').reset_index()
diet=pd.concat([aggregate(n,'neobat'),aggregate(other,'other')],ignore_index=True)
diet.to_csv(O/'diet_aggregates.csv',index=False)
qa=diet.query("channel=='neobat' and eligible").set_index('key')
qb=diet.query("channel=='other' and eligible").set_index('key')
joint=qa[['tree']].join(qb[['tree']],how='inner',rsuffix='_other')
pd.DataFrame([dict(neobat_valid_rows=len(n),label_unique=len(label_sets),conflicting_labels=int((~label_sets.isin(['Tree','Shrub'])).sum()),consistent_labels=len(lookup),other_exact_rows=len(other),fruit_eligible_neobat=len(qa),fruit_eligible_other=len(qb),matched_species=len(joint),matched_mae=(joint.tree-joint.tree_other).abs().mean(),matched_r=joint.tree.corr(joint.tree_other))]).to_csv(O/'diet_audit.csv',index=False)
U=U.join(qa[['tree']])
specs={'morph':['mass','t3','t5'],'acoustic':['mass','peak','band'],'joint':['mass','t3','t5','peak','band']}
def scale(train,test,cols):
    if len(cols)==0:return np.zeros((len(train),0)),np.zeros((len(test),0))
    z=train[cols].to_numpy(float);v=test[cols].to_numpy(float)
    mu=z.mean(0);sd=z.std(0);sd=np.where(sd>1e-10,sd,1.)
    return (z-mu)/sd,(v-mu)/sd
def ridge_diet(train,test,cols):
    if len(train)<max(5,len(cols)+2) or train.genus.nunique()<2:return None
    z,v=scale(train,test,cols)
    y=train.tree.values
    b=np.linalg.solve(z.T@z+np.eye(z.shape[1]),z.T@(y-y.mean())) if len(cols) else np.zeros(0)
    return np.clip(y.mean()+v@b,0,1)
diet_pred=[];coverage=[]
for spec,cols in specs.items():
    q=U.dropna(subset=cols+['tree','genus'])
    for axis in ['genus','key']:
        ids=q.genus if axis=='genus' else q.index.to_series()
        for hold in sorted(ids.unique()):
            tr=q[ids.ne(hold)];te=q[ids.eq(hold)]
            models={'intercept':[],'mass':['mass'],'traits':cols}
            preds={k:ridge_diet(tr,te,x) for k,x in models.items()}
            if any(v is None for v in preds.values()):continue
            for j,(key,row) in enumerate(te.iterrows()):
                for model,yhat in preds.items():
                    diet_pred.append(dict(spec=spec,split=axis,hold=hold,key=key,genus=row.genus,model=model,observed=row.tree,predicted=yhat[j],n_train=len(tr),g_train=tr.genus.nunique(),other=qb.at[key,'tree'] if key in qb.index else np.nan))
        coverage.append(dict(stage='diet',spec=spec,subset=axis,rows=len(q),species=len(q),forests=np.nan,genera=q.genus.nunique()))
dp=pd.DataFrame(diet_pred)
dp['se']=(dp.predicted-dp.observed)**2
dp['other_se']=(dp.predicted-dp.other)**2
dp.to_csv(O/'diet_predictions.csv',index=False)
ds=[]
for k,g in dp.groupby(['spec','split','model']):
    ds.append(dict(zip(['spec','split','model'],k),species=g.key.nunique(),genera=g.genus.nunique(),mse=g.se.mean(),r=g.predicted.corr(g.observed),other_n=g.other.notna().sum(),other_mse=g.other_se.mean()))
pd.DataFrame(ds).to_csv(O/'diet_scores.csv',index=False)
# Exact upper capture response: PR151's stored offset is lower/upper; flip sign.
q=A.query("reason=='eligible' and family=='Phyllostomidae' and guild=='fruit'").copy()
assert ((q.upper_n+q.lower_n)==q.n).all() and (q[['upper_e','lower_e']]>0).all().all()
assert np.allclose(q.offset,np.log(q.lower_e/q.upper_e))
assert not q[['forest','source_id','panel','key']].duplicated().any()
q=q[['forest','source_id','panel','key','upper_n','lower_n','upper_e','lower_e','n','block0']].merge(U.reset_index(),on='key',validate='many_to_one')
q['offset']=np.log(q.upper_e/q.lower_e)
q['upper_adjusted']=(q.upper_n/q.upper_e)/(q.upper_n/q.upper_e+q.lower_n/q.lower_e)
q=q.join(E[['lower','upper30']].rename(columns={'lower':'gedi_lower','upper30':'gedi_upper30'}),on='forest').join(C[['temperature','rh']],on='forest')
def forestweight(d):
    return (1/d.groupby('forest').key.transform('size')/d.forest.nunique()).to_numpy()
def logistic_fit(tr,te,cols,alpha=.05):
    Z,V=scale(tr,te,cols)
    X=np.c_[np.ones(len(tr)),Z];Y=np.c_[np.ones(len(te)),V]
    w=forestweight(tr);p=(tr.upper_n/tr.n).to_numpy(float);off=tr.offset.to_numpy(float)
    def fun(b):
        eta=X@b+off
        return float(w@(np.logaddexp(0,eta)-p*eta)+alpha/2*(b[1:]@b[1:])),X.T@(w*(expit(eta)-p))+np.r_[0.,alpha*b[1:]]
    opt=minimize(fun,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1e-9,'maxiter':300})
    if not np.isfinite(opt.fun) or np.linalg.norm(opt.jac,np.inf)>1e-6:return None
    eta=Y@opt.x+te.offset.to_numpy()
    ll=np.logaddexp(0,eta)-(te.upper_n/te.n).to_numpy()*eta
    return ll,expit(eta),expit(Y@opt.x),opt.x
capture_pred=[];coeff=[]
def fit_stage_a(spec,train,test,outer_genus=None):
    cols=specs[spec];diet0=U.dropna(subset=cols+['tree','genus'])
    if outer_genus is not None:diet0=diet0[diet0.genus.ne(outer_genus)]
    def pred(z, terms):
        r=np.full(len(z),np.nan)
        for gen in z.genus.unique():
            good=z.genus.eq(gen)
            a=diet0[diet0.genus.ne(gen)]
            pred=ridge_diet(a,z[good],terms)
            if pred is not None:r[good.to_numpy()]=pred
        return r
    return pred(train,cols),pred(test,cols),pred(train,[]),pred(test,[])

def capture_compare(rows,spec,subset,env):
    cols=specs[spec]
    base=rows.dropna(subset=cols+['tree','genus']+env).reset_index(drop=True)
    coverage.append(dict(stage='capture',spec=spec,subset=subset,rows=len(base),species=base.key.nunique(),forests=base.forest.nunique(),genera=base.genus.nunique()))
    if base.forest.nunique()<5 or base.key.nunique()<8:return
    models={'intercept':[]+env,'mass':['mass']+env,'traits':cols+env,
            'measured_resource':['tree']+env,'mass_measured':['mass','tree']+env,
            'traits_measured':cols+['tree']+env,'mass_predicted':['mass','pred_tree']+env,
            'traits_predicted':cols+['pred_tree']+env,
            'mass_crossfit_mean':['mass','mean_tree']+env,'traits_crossfit_mean':cols+['mean_tree']+env}
    for split in ['forest','forest_genus']:
        for forest in sorted(base.forest.unique()):
            for genus in (sorted(base.loc[base.forest.eq(forest),'genus'].unique()) if split=='forest_genus' else [None]):
                tr=base[base.forest.ne(forest)].copy();te=base[base.forest.eq(forest)].copy()
                if genus is not None:tr=tr[tr.genus.ne(genus)];te=te[te.genus.eq(genus)]
                if tr.forest.nunique()<4 or tr.key.nunique()<7 or not len(te):continue
                tr['pred_tree'],te['pred_tree'],tr['mean_tree'],te['mean_tree']=fit_stage_a(spec,tr,te,genus)
                # Equal-row comparisons: if any prediction failed, reject the entire fold.
                if tr.pred_tree.isna().any() or te.pred_tree.isna().any():continue
                pred={k:logistic_fit(tr,te,c) for k,c in models.items()}
                if any(v is None for v in pred.values()):continue
                for name,(loss,p,pa,b) in pred.items():
                    for j,row in enumerate(te.itertuples()):
                        capture_pred.append(dict(spec=spec,subset=subset,split=split,forest=forest,held_genus=genus or '',key=row.key,genus=row.genus,block=row.block0,n=row.n,upper_n=row.upper_n,upper_e=row.upper_e,lower_e=row.lower_e,model=name,logloss=loss[j],prob_observed=p[j],prob_equal_effort=pa[j],upper_adjusted=row.upper_adjusted,measured_tree=row.tree,pred_tree=row.pred_tree,mean_tree=row.mean_tree,train_forests=tr.forest.nunique(),train_species=tr.key.nunique()))
    # Descriptive standardized association on same rows with panel centering,
    # not a causal effect and not a probability prediction.
    h=base.copy();h=h[h.groupby('block0').key.transform('nunique')>=2]
    if h.forest.nunique()<3:return
    for name,cc in {'traits':cols,'measured_resource':['tree'],'traits_measured':cols+['tree']}.items():
        Z,_=scale(h,h,cc)
        z=pd.DataFrame(Z,index=h.index,columns=cc);z['y']=h.upper_adjusted
        residual=z-z.groupby(h.block0).transform('mean')
        X=residual[cc].to_numpy();y=residual.y.to_numpy();w=forestweight(h)
        if np.linalg.matrix_rank(X)<len(cc):continue
        b=np.linalg.lstsq(X*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0]
        for c,v in zip(cc,b):coeff.append(dict(spec=spec,subset=subset,model=name,term=c,beta=v,rows=len(h),species=h.key.nunique(),forests=h.forest.nunique()))

for spec in specs:
  for threshold in [5,1]:
    b=q[q.n>=threshold]
    capture_compare(b,spec,f'n{threshold}',[])
  b=q[q.n>=5]
  capture_compare(b,spec,'n5_GEDI',['gedi_lower','gedi_upper30'])
  capture_compare(b,spec,'n5_climate',['temperature','rh'])

cp=pd.DataFrame(capture_pred)
cp.to_csv(O/'capture_predictions.csv',index=False)
if not cp.empty:
    assert cp.groupby(['spec','subset','split','forest','held_genus','key','block']).model.nunique().eq(10).all()
    # Paired per-row score and forest-equal summaries, joint folds aggregate all held genera within forest.
    cs=cp.groupby(['spec','subset','split','forest','model']).agg(logloss=('logloss','mean'),rows=('key','size'),species=('key','nunique')).reset_index()
    cs.to_csv(O/'capture_forest_scores.csv',index=False)
    score=cs.groupby(['spec','subset','split','model']).agg(mean_logloss=('logloss','mean'),forests=('forest','nunique'),rows=('rows','sum')).reset_index()
    piv=cs.pivot(index=['spec','subset','split','forest'],columns='model',values='logloss')
    gains=[]
    for c,target in [('mass','traits'),('traits','traits_measured'),('traits','traits_predicted'),('mass','mass_measured'),('mass','mass_predicted'),('traits','traits_crossfit_mean'),('traits_crossfit_mean','traits_predicted'),('intercept','traits_predicted'),('intercept','traits_measured'),('intercept','measured_resource')]:
        x=(piv[c]-piv[target]).rename('gain').reset_index()
        for k,g in x.groupby(['spec','subset','split']):
            gains.append(dict(zip(['spec','subset','split'],k),baseline=c,added=target,forests=len(g),gain_mean=g.gain.mean(),positive_forests=int(g.gain.gt(0).sum()),gain_min=g.gain.min(),gain_max=g.gain.max()))
    pd.DataFrame(gains).to_csv(O/'capture_gains.csv',index=False)
    score.to_csv(O/'capture_scores.csv',index=False)
pd.DataFrame(coeff).to_csv(O/'within_panel_associations.csv',index=False)
pd.DataFrame(coverage).to_csv(O/'coverage.csv',index=False)
# Resource availability audit: literal site and layer joins (no silent approximate join).
audit=[]
for source,g in Rsrc.groupby('source'):
    matched=set(g.site.dropna()) & set(L.landscape_id.dropna())
    audit.append(dict(source=source,rows=len(g),sites=g.site.nunique(),taxa=g.taxon.nunique(),layer_rows=g.layer.notna().sum(),date_rows=g.date.notna().sum(),shared_literal_sites='|'.join(sorted(matched)),unit='|'.join(sorted(g.unit.dropna().unique())[:5])))
pd.DataFrame(audit).to_csv(O/'resource_coverage.csv',index=False)
# Cistrone original plot strata: presence of matching prey links, irrespective of target outcome.
ap=Rsrc[Rsrc.site.eq('Apennines')]
bat=L[L.source_id.eq('A2:cistrone_plots')].copy()
z=F.copy() # F currently plant-only, re-read original insect names for exact join.
raw=pd.read_csv(R/'database/tables/food_links.csv.gz',low_memory=False)
raw=raw[raw.food_kind.str.contains('insect|arthropod',case=False,na=False)&(raw['count'].isna()|raw['count'].gt(0))].copy()
raw['label']=raw.food.fillna('').str.lower().str.strip().str.replace(r'\s+\([a-z]+\)$','',regex=True)
prey=set(ap.taxon.str.lower());ks=set(bat.accepted_key.dropna())
k=raw[raw.accepted_key.isin(ks)&raw.label.isin(prey)]
pp=bat.groupby('accepted_key').agg(n=('count','sum'),effort_rows=('effort','count')).join(k.groupby('accepted_key').agg(matched_prey=('label','nunique'),diet_studies=('study','nunique')))
pp[['matched_prey','diet_studies']]=pp[['matched_prey','diet_studies']].fillna(0).astype(int)
pp.to_csv(O/'apennines_prey_overlap.csv')
am=Rsrc[Rsrc.site.str.startswith('Amana',na=False)]
am_bat=L[L.source_id.eq('A2:amana_capture_annex')]
pd.DataFrame([dict(dataset='Apennines',resource_rows=len(ap),shared_plots=len(set(ap['plot'])&set(bat.station)),resource_taxa=ap.taxon.nunique(),bat_species=len(ks),bat_rows=len(bat),effort_rows=bat.effort.notna().sum(),prey_matched_species=k.accepted_key.nunique(),date_rows=ap.date.notna().sum(),note='exact species links sparse; plot efforts missing'),
              dict(dataset='Amana',resource_rows=len(am),shared_plots=0,resource_taxa=am.taxon.nunique(),bat_species=am_bat.accepted_key.nunique(),bat_rows=len(am_bat),effort_rows=am_bat.effort.notna().sum(),prey_matched_species=np.nan,date_rows=am.date.notna().sum(),note='three habitat labels known but resource bank/matrix and capture seasonal panels not matched; high/low are four plant genera, not a complete inventory')]).to_csv(O/'resource_join_audit.csv',index=False)
pd.DataFrame(inputs,columns=['path','sha256','git_blob']).assign(parent=PARENT).to_csv(O/'input_receipts.csv',index=False)
print(pd.read_csv(O/'diet_audit.csv').to_string(index=False))
print(pd.read_csv(O/'coverage.csv').to_string(index=False))
print(pd.read_csv(O/'diet_scores.csv').to_string(index=False))
if not cp.empty:print(pd.read_csv(O/'capture_gains.csv').query("subset=='n5' and split=='forest'").to_string(index=False))
