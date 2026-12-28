"""Measured height/food-profile transfer pilot. Source workbooks from archived actions.
python analysis/measured_resource_heights_v1/run.py --artifacts ../artifacts
Run from repo root. No network reads, no inferred zero catches.
"""
from pathlib import Path
import argparse, hashlib, io, itertools, json, re, zipfile
import numpy as np
import pandas as pd
from scipy.special import expit, softmax
from scipy.optimize import minimize

ap=argparse.ArgumentParser()
ap.add_argument('--artifacts',type=Path,required=True)
ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
args=ap.parse_args(); out=args.out;out.mkdir(parents=True,exist_ok=True)
src=Path('database/tables'); food=pd.read_csv(src/'food_links.csv.gz')
trait=pd.read_csv(src/'traits.csv.gz').set_index('accepted_key')
res=pd.read_csv(src/'resources.csv.gz')
orders=['Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera']
map_order={
'Agrotis ipsilon':'Lepidoptera','Alcis bastelbergi':'Lepidoptera','Amata phegea':'Lepidoptera',
'Arctornis l-nigrum':'Lepidoptera','Biston betularia':'Lepidoptera','Lymantria monacha':'Lepidoptera',
'Crambus pascuella':'Lepidoptera','Tuta absoluta':'Lepidoptera','Eilema caniola':'Lepidoptera',
'Orgyia antiqua':'Lepidoptera','Catocala ilia':'Lepidoptera','Pscoparia basistrigalis':'Lepidoptera',
'Eudonia lacustrata':'Lepidoptera','Tineola bisselliella':'Lepidoptera',
'Camponotus vagus':'Hymenoptera','Temnothorax nylanderi':'Hymenoptera','Meteorus pendulus':'Hymenoptera',
'Sinodendron cylindricum':'Coleoptera','Scathophaga stercoraria':'Diptera','Brevicornu foliatum':'Diptera',
'Allogamus ausoniae':'Trichoptera','Pseudolynchia canariensis':'Diptera','Cylindromyia rufipes':'Diptera'}
summary={}; receipts=[]
def hashbytes(b):return hashlib.sha256(b).hexdigest()
def wb(z,name,**kw):
    b=z.read(name);receipts.append({'member':name,'sha256':hashbytes(b),'size':len(b)})
    return pd.read_excel(io.BytesIO(b),**kw)
def save(d,name):
    d.to_csv(out/name,index=False,float_format='%.12g')
def name(s):
    s=str(s).strip().lower()
    return s if re.fullmatch(r'[a-z]+ [a-z][a-z-]+',s) and s.split()[1] not in {'sp','spp','cf','aff','indet','unknown'} else None
# Fruit crops measured, not inferred from plant height.
with zipfile.ZipFile(args.artifacts/'15978184699.zip') as z:
    f=wb(z,'84dbae1552ac_mwplant_with_fruit_means.xlsx',sheet_name='Ripe Only')
assert f.Plant_ID.is_unique and f.ripeness.eq('R').all()
f['taxon']=f.Species_Full.map(name);f['lo']=pd.to_numeric(f.F_Min_Height_m,errors='coerce');f['hi']=pd.to_numeric(f.F_Max_Height_m,errors='coerce')
valid=np.isfinite(f.lo)&np.isfinite(f.hi)&(f.lo>=0)&(f.hi>=f.lo)
ff=f[valid&f.taxon.notna()].copy();ff['mid']=(ff.lo+ff.hi)/2
g=ff.groupby(['taxon','Elevation_m']).agg(n=('Plant_ID','size'),min_m=('lo','min'),max_m=('hi','max'),mid_mean_m=('mid','mean')).reset_index()
save(g,'png_fruit_height_by_elevation.csv')
p=ff.groupby('taxon').agg(n=('Plant_ID','size'),min_m=('lo','min'),max_m=('hi','max'),mid_mean_m=('mid','mean')).reset_index()
p['resource_source']='PNG_Hazell_Figshare30043075'
bor=res[res.kind.eq('height of the fig crop')&res.site.eq('Borneo')].copy()
bor['taxon']=bor.taxon.map(name)
bor=bor[bor.taxon.notna()&np.isfinite(bor.value_lo)&np.isfinite(bor.value_hi)&(bor.value_lo>=0)&(bor.value_hi>=bor.value_lo)]
assert not bor.taxon.duplicated().any()
q=bor.rename(columns={'value_lo':'min_m','value_hi':'max_m','value':'mid_mean_m'})[['taxon','min_m','max_m','mid_mean_m']].copy();q['n']=np.nan;q['resource_source']='Borneo_Shanahan2000'
plants=pd.concat([p,q],ignore_index=True)
save(plants,'fruit_species_profiles.csv')
diet=food[food.food_kind.eq('plant, fruit')].copy();diet['taxon']=diet.food.map(name);diet=diet.dropna(subset=['taxon','accepted_key'])
dlinks=diet[['accepted_key','taxon']].drop_duplicates()
den=dlinks.groupby('accepted_key').taxon.nunique().rename('documented_exact_fruit_taxa')
m=dlinks.merge(plants,on='taxon');m=m.merge(diet.groupby(['accepted_key','taxon']).source.nunique().rename('diet_source_count').reset_index())
save(m,'fruit_exact_links.csv')
bs=m.groupby(['resource_source','accepted_key']).agg(n_matched=('taxon','nunique'),min_m=('min_m','min'),max_m=('max_m','max'),mean_mid_m=('mid_mean_m','mean')).reset_index().merge(den,on='accepted_key')
bs['portfolio_coverage']=bs.n_matched/bs.documented_exact_fruit_taxa
save(bs,'fruit_bat_profiles.csv')
summary['fruit']={'ripe_rows':len(f),'unique_raw_labels':f.Species_Full.nunique(),'valid_intervals':int(valid.sum()),'valid_exact_binomial_individuals':len(ff),'png_exact_plant_species':p.taxon.nunique(),'borneo_species':len(q),'exact_fruit_links_total':len(dlinks),'bat_species_with_exact_fruit_links':dlinks.accepted_key.nunique(),'coverage_by_source':{}}
for srcname,sub in bs.groupby('resource_source'):
    mm=m[m.resource_source.eq(srcname)]
    summary['fruit']['coverage_by_source'][srcname]={'matched_bats':len(sub),'matched_pairs':len(mm),'matched_plants':mm.taxon.nunique(),'bats_ge2_foods':int((sub.n_matched>=2).sum()),'bats_ge3_foods':int((sub.n_matched>=3).sum()),'median_portfolio_coverage':float(sub.portfolio_coverage.median())}
# Independent source ordinal positive records, not fractions of diet biomass.
af=food[food.source.eq('doi:10.6084/m9.figshare.23587260')&food.food_kind.eq('insect')&food.food.isin(orders)&food['count'].isin([1,2])].dropna(subset=['accepted_key'])
code=af.pivot_table(index='accepted_key',columns='food',values='count',aggfunc='max').reindex(columns=orders).fillna(0)
assert (code.sum(axis=1)>0).all()
w=code.div(code.sum(axis=1),axis=0)
sm=code+0.5;sm=sm.div(sm.sum(axis=1),axis=0)
logp=np.log(sm);clr=logp.sub(logp.mean(axis=1),axis=0)
save(code.reset_index(),'afrobat_order_codes.csv')
summary['afrobat']={'species':len(code),'genera':len({a.split('_')[0] for a in code.index}),'source_positive_entries':len(af),'duplicate_entries':int(af.duplicated(['accepted_key','food']).sum()),'conflicting_entries':int((af.groupby(['accepted_key','food'])['count'].nunique()>1).sum()),'nonlisted_codes_not_known_absences':True}
digits=pd.read_csv('analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')[['t3','t5']]
assert digits.index.is_unique and trait.index.is_unique
t=trait.join(digits)
features={'morph':['mass_g','forearm_mm','aspect_ratio','wing_loading_N_m2'],'acoustic':['peak_frequency_khz','call_bandwidth_khz','call_duration_ms'],'digit':['mass_g','t3','t5']}
for c in {x for v in features.values() for x in v}:
    if c not in ['t3','t5']:t[c]=np.log(t[c].where(t[c]>0))
def ridge_prediction(X,Y,Xq):
    mu=X.mean(axis=0); sd=X.std(axis=0);sd[sd<1e-12]=1
    Z=(X-mu)/sd;Zq=(Xq-mu)/sd
    ym=Y.mean(axis=0)
    beta=np.linalg.solve(Z.T@Z+len(Z)*np.eye(Z.shape[1]),Z.T@(Y-ym))
    return softmax(ym+Zq@beta,axis=1)
def model_cv(cols,block):
    joined=t[cols].join(clr,how='inner').dropna()
    genus=np.array([k.split('_')[0] for k in joined.index])
    X=joined[cols].to_numpy(); Y=joined[orders].to_numpy()
    result=[]
    for g in sorted(set(genus)):
        test=genus==g;train=~test
        if train.sum()<10:continue
        preds=ridge_prediction(X[train],Y[train],X[test])
        mean=np.repeat(sm.loc[joined.index[train]].mean(axis=0).to_numpy()[None,:],test.sum(),axis=0)
        # Same support baseline uses mass only if included.
        base=(ridge_prediction(X[train][:,[cols.index('mass_g')]],Y[train],X[test][:,[cols.index('mass_g')]]) if 'mass_g' in cols else None)
        for i, k in enumerate(joined.index[test]):
            actual=sm.loc[k].to_numpy()
            for key, pp in [('trait',preds[i]),('training_mean',mean[i])]+([('mass_only',base[i])] if base is not None else []):
                row={'block':block,'bat':k,'genus':g,'model':key,'train_n':int(train.sum()),'loss':float(-actual@np.log(pp))}
                row.update({o:pp[j] for j,o in enumerate(orders)});result.append(row)
    return pd.DataFrame(result)
cv=pd.concat([model_cv(v,k) for k,v in features.items()],ignore_index=True)
save(cv,'trait_order_predictions.csv')
sco=cv.groupby(['block','model']).agg(species=('bat','nunique'),genera=('genus','nunique'),mean_logloss=('loss','mean')).reset_index()
save(sco,'trait_order_scores.csv');summary['trait_order']=sco.to_dict('records')
# Original local trap and bat surveys.
with zipfile.ZipFile(args.artifacts/'16483420774.zip') as z:
    ins=wb(z,'mmc1.xlsx'); bats=wb(z,'mmc2.xlsx')
ins=ins[ins.Plot.str.fullmatch(r'Plot \d+',na=False)].copy()
assert len(ins)==40 and not ins.duplicated(['Plot','Stratum']).any() and set(ins.Stratum)=={'ground','canopy'}
assert set(ins.columns[6:-1])==set(map_order)
assert ins.n_traps.eq(1).all()
assert ins[list(map_order)].sum().sum()==1123
assert ins[list(map_order)].sum(axis=1).eq(ins.Total_individuals).all()
for o in orders:ins[o]=ins[[k for k,v in map_order.items() if v==o]].sum(axis=1)/ins.n_traps
batcols=list(bats.columns[3:20]);bats.Stratum=bats.Stratum.str.lower()
assert len(bats)==80 and not bats.duplicated(['Plot','Stratum','Night']).any()
assert bats.groupby(['Plot','Stratum']).Night.nunique().eq(2).all() and bats[batcols].sum().sum()==1301
assert bats[batcols].sum(axis=1).eq(bats.Total_bat_passes).all()
# Verify canonical duplicate of original source.
canonical=res[res.site.eq('Apennines')&res.kind.eq('insects in traps')]
raw_long=ins.melt(id_vars=['Plot','Stratum'],value_vars=list(map_order),value_name='source_count',var_name='taxon').rename(columns={'Plot':'plot','Stratum':'layer'})
j=canonical.merge(raw_long,on=['plot','layer','taxon'],validate='one_to_one')
assert len(j)==920 and j.value.eq(j.source_count).all()
save(pd.DataFrame([{'taxon':k,'order':v} for k,v in map_order.items()]),'trap_taxon_order_crosswalk.csv')
save(ins[['Plot','Stratum','Height_m','n_traps','Clear_canopy_%','Total_individuals']+orders],'plot_order_counts.csv')
bp=bats.groupby(['Plot','Stratum'])[batcols].sum().reset_index()
all_pass=bp.melt(id_vars=['Plot','Stratum'],value_vars=batcols,var_name='name',value_name='passes').pivot(index=['Plot','name'],columns='Stratum',values='passes').reset_index()
all_pass['n']=all_pass.canopy+all_pass.ground
all_pass['key']=all_pass.name.str.lower().str.replace(' cf ',' ',regex=False).str.replace(' ','_',regex=False)
all_pass['exact']=~all_pass.name.str.contains(r'cf|/|unidentified',case=False,regex=True)
all_pass['has_profile']=all_pass.key.isin(w.index)
all_pass['positive_plots']=all_pass.groupby('name').n.transform(lambda s:(s>0).sum())
save(all_pass,'paired_bat_passes.csv')
ip=ins.set_index(['Plot','Stratum']).sort_index();plots=sorted(ins.Plot.unique())
summary['local']={'plots':len(plots),'insect_counts':1123,'bat_passes':1301,'nominal_traps_per_layer':1,'nominal_nights_per_layer':2,'trap_effort_hours_available':False,'bat_actual_uptime_available':False,'recorder_height_columns_available':False,'acoustic_groups':len(batcols),'canonical_insect_records_exactly_reproduced':len(j),'insect_trap_height_range_ground':[float(ins[ins.Stratum.eq('ground')].Height_m.min()),float(ins[ins.Stratum.eq('ground')].Height_m.max())],'insect_trap_height_range_canopy':[float(ins[ins.Stratum.eq('canopy')].Height_m.min()),float(ins[ins.Stratum.eq('canopy')].Height_m.max())]}
# Fit leave-plot binomial model with equal species-plot weight rather than high-activity dominance.
def local_rows(exact=True,morph=False):
    d=all_pass[all_pass.has_profile&(all_pass.n>0)&(all_pass.positive_plots>=3)&(all_pass.exact if exact else (~all_pass.name.str.contains('/|unidentified',regex=True)))].copy()
    if morph:
        d=d[d.key.isin(cv[(cv.block=='morph')&(cv.model=='trait')].bat)]
    d=d.reset_index(drop=True);d['y']=d.canopy/d.n
    d['open_diff']=[ip.loc[(p,'canopy'),'Clear_canopy_%']-ip.loc[(p,'ground'),'Clear_canopy_%'] for p in d.Plot]
    return d
def ratios(d,weights,eps):
    G=np.vstack([ip.loc[(p,'ground'),orders].to_numpy(float) for p in d.Plot])
    C=np.vstack([ip.loc[(p,'canopy'),orders].to_numpy(float) for p in d.Plot])
    wd=np.vstack([weights.loc[k,orders].to_numpy(float) for k in d.key])
    return np.log((np.sum(C*wd,axis=1)+eps)/(np.sum(G*wd,axis=1)+eps))
def design(d,weights,eps):
    cols=dict(open_diff=d.open_diff.to_numpy(),total=np.array([np.log((ip.loc[(p,'canopy'),'Total_individuals']+eps)/(ip.loc[(p,'ground'),'Total_individuals']+eps)) for p in d.Plot]),weighted=ratios(d,weights,eps))
    return cols
def fitcv(d,cols,features):
    if len(d)==0:return np.array([])
    Xbase=pd.get_dummies(d.key,dtype=float).to_numpy()
    Xc=np.column_stack([cols[x] for x in features])
    y=d.y.to_numpy(); pp=np.zeros(len(d))
    for p in sorted(d.Plot.unique()):
        te=d.Plot.eq(p).to_numpy();tr=~te
        # Every eligible species has >=3 positive plots.
        assert set(d.key[te]).issubset(set(d.key[tr]))
        mu=Xc[tr].mean(axis=0);sd=Xc[tr].std(axis=0);sd[sd<1e-12]=1
        X=np.column_stack([np.ones(len(d)),Xbase,(Xc-mu)/sd]); Xt=X[tr]; yt=y[tr]
        pen=np.ones(X.shape[1]);pen[0]=0
        def fun(beta):
            a=Xt@beta
            loss=np.mean(np.logaddexp(0,a)-yt*a)+0.05/2*np.sum(pen*beta**2)
            grad=Xt.T@(expit(a)-yt)/len(a)+0.05*pen*beta
            return loss,grad
        opt=minimize(fun,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'gtol':1e-8})
        assert opt.success
        pp[te]=expit(X[te]@opt.x)
    return pp
def losses(y,p):return -y*np.log(np.clip(p,1e-12,1))-(1-y)*np.log(np.clip(1-p,1e-12,1))
outputs=[];permout=[];scores=[];gains=[]
def record(d,tag,eps,model,pr):
    r=d[['Plot','name','key','n','canopy','ground','y']].copy();r['cohort']=tag;r['epsilon']=eps;r['model']=model;r['prediction']=pr;r['loss']=losses(r.y,pr)
    outputs.append(r);return r
for exact in [True,False]:
    d=local_rows(exact)
    tag='exact' if exact else 'including_cf'
    summary['local'][tag]={'taxa':sorted(d.name.unique()),'rows':len(d),'plots':d.Plot.nunique(),'passes':int(d.n.sum())}
    if d.key.nunique()<2:continue
    uniform=pd.DataFrame(1/len(orders),index=w.index,columns=orders)
    for eps in [0.5,0.1,1.0]:
        c=design(d,w,eps);u=design(d,uniform,eps)
        for md,cs,fs in [('structure',c,['open_diff']),('total',c,['open_diff','total']),('diet',c,['open_diff','weighted']),('total_plus_diet',c,['open_diff','total','weighted']),('total_plus_uniform',u,['open_diff','total','weighted'])]:
            record(d,tag,eps,md,fitcv(d,cs,fs))
    # Shuffle full diet profiles over focal species (null on biological correspondence).
    ks=sorted(d.key.unique());base=design(d,w,0.5)
    v=fitcv(d,base,['open_diff','total']);base_loss=losses(d.y,v)
    def eval_perm(ix):
        wp=w.copy();wp.loc[ks]=w.loc[[ks[i] for i in ix]].to_numpy()
        u=design(d,wp,0.5);p=fitcv(d,u,['open_diff','total','weighted'])
        return float((base_loss-losses(d.y,p)).groupby(d.Plot).mean().mean())
    obs=eval_perm(range(len(ks)))
    if len(ks)<=6: perms=list(itertools.permutations(range(len(ks))))
    else:perms=[tuple(range(len(ks)))]+[tuple(np.random.default_rng(472+i).permutation(len(ks))) for i in range(199)]
    for ix in perms:permout.append({'cohort':tag,'perm':','.join(map(str,ix)),'gain':eval_perm(ix),'identity':tuple(ix)==tuple(range(len(ks)))})
    pp=pd.DataFrame([r for r in permout if r['cohort']==tag]);summary['local'][tag].update({'perm_n':len(pp),'permutation_gain':obs,'p_ge':float((pp.gain>=obs-1e-10).mean())})
# Independent trait prediction vs genus-holdout mean, supported local exact cohort.
# digit cohort appended after primary fit as explicitly exploratory.
for block in ['morph','digit']:
    tag=block+'_matched'
    d=local_rows(True,False)
    d=d[d.key.isin(cv[(cv.block==block)&(cv.model=='trait')].bat)].reset_index(drop=True)
    summary['local'][tag]={'taxa':sorted(d.name.unique()),'rows':len(d),'plots':d.Plot.nunique(),'passes':int(d.n.sum())}
    if len(d) and d.key.nunique()>=2:
        cf=cv[cv.block.eq(block)].set_index(['model','bat'])
        for mode in ['trait','training_mean','mass_only']:
            ww=cf.loc[mode,orders]
            c=design(d,ww,0.5)
            record(d,tag,0.5,mode,fitcv(d,c,['open_diff','total','weighted']))
        c=design(d,w,0.5)
        for md,fs in [('total',['open_diff','total']),('documented',['open_diff','total','weighted'])]:
            record(d,tag,0.5,md,fitcv(d,c,fs))
rp=pd.concat(outputs,ignore_index=True)
save(rp,'local_predictions.csv')
pp=pd.DataFrame(permout);save(pp,'diet_permutations.csv')
for (tag,e),d in rp.groupby(['cohort','epsilon']):
    pl=d.groupby(['model','Plot']).loss.mean().unstack(0)
    for md in pl:
        scores.append({'cohort':tag,'epsilon':e,'model':md,'plots':len(pl),'loss':pl[md].mean()})
    for base,alt in [('structure','total'),('structure','diet'),('total','total_plus_diet'),('total','total_plus_uniform'),('total_plus_uniform','total_plus_diet'),('training_mean','trait'),('mass_only','trait'),('total','trait'),('total','documented')]:
        if base not in pl or alt not in pl:continue
        g=pl[base]-pl[alt];loo=(g.sum()-g)/(len(g)-1)
        gains.append({'cohort':tag,'epsilon':e,'base':base,'test':alt,'mean_gain':g.mean(),'plot_wins':int((g>0).sum()),'plots':len(g),'min_delete_plot':loo.min(),'max_delete_plot':loo.max()})
save(pd.DataFrame(scores),'local_scores.csv');save(pd.DataFrame(gains),'local_gains.csv')
for p in [src/'food_links.csv.gz',src/'traits.csv.gz',src/'resources.csv.gz',Path('analysis/ct_segment_roles_v1/total_traits.csv')]:
    b=p.read_bytes();receipts.append({'member':str(p),'sha256':hashbytes(b),'size':len(b)})
save(pd.DataFrame(receipts),'source_receipts.csv')
(out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print(json.dumps(summary,indent=2))
