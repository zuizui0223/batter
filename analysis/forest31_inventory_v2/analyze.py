"""Plant-only abundance-weighted vertical potential, fixed 31-forest bat comparison.
Independent plant fruit type and height traits; no observed bat diet enters exposure.
"""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.special import ndtr
P=Path(__file__).parent;I=P/'inputs';O=P/'outputs';O.mkdir(exist_ok=True)
def read(n):return pd.read_csv(I/n,low_memory=False)
def save(d,n):d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
d=read('inventory_taxon_rows.csv.gz')
g=read('gift_plant_traits.csv.gz');mor=read('fleshy_species_evidence.csv');crop=read('manu_crop_traits.csv');th=read('tallo_species_height.csv')
positive=set(mor.plant)|set(g[(g.trait.eq('fleshy')&g.trait_value.eq('fleshy'))|(g.trait.eq('type')&g.trait_value.isin(['berry','drupe','baccate','pome']))].plant)
negative=set(g[g.trait.eq('fleshy')&g.trait_value.eq('dry')].plant)
H=pd.DataFrame({'plant':sorted(d.plant.dropna().unique())})
H['fleshy_confirmed']=H.plant.isin(positive-negative);H['fruit_conflict']=H.plant.isin(positive&negative)
H['dry_confirmed']=H.plant.isin(negative-positive)
for tr in ['meanheight','maxheight']:
 q=g[g.trait.eq(tr)].copy();q['v']=pd.to_numeric(q.trait_value,errors='coerce');q=q[q.v.between(.05,120)];H[tr]=H.plant.map(q.groupby('plant').v.median())
H=H.merge(th.rename(columns={'height_m':'tallo_median','n':'tallo_n','q10':'tallo_q10','q90':'tallo_q90'}),on='plant',how='left',validate='one_to_one')
H=H.merge(crop.groupby('plant').agg(manu_height=('plant_height_m','median'),crop_mass_g=('crop_mass_g','median')),on='plant',how='left',validate='one_to_one')
H['h']=np.nan;H['height_source']='missing'
for h,source,test in [('manu_height','Manu fruiting plant height',H.manu_height.gt(0)),('tallo_median','Tallo measured tree median',H.tallo_n.ge(5)&H.tallo_median.gt(0)),('meanheight','GIFT mean height',H.meanheight.gt(0)),('maxheight','0.65 x GIFT maximum height',H.maxheight.gt(0))]:
 test=test&H.h.isna();H.loc[test,'h']=H.loc[test,h]*(.65 if h=='maxheight' else 1);H.loc[test,'height_source']=source
H['sigma']=.45
sel=H.height_source.eq('Tallo measured tree median')&H.tallo_q10.gt(0)&H.tallo_q90.gt(0)
H.loc[sel,'sigma']=((np.log(H.loc[sel,'tallo_q90'])-np.log(H.loc[sel,'tallo_q10']))/2.563).clip(.2,.85)
ph=read('harvard_species_month.csv');ph['prob']=(ph.fruit_positive+1)/(ph.specimens+2)
phs=ph[ph.specimens.ge(2)].groupby('plant').agg(phen_months=('month','nunique'),phen_specimens=('specimens','sum'),phen_equal_month=('prob','mean'))
phs.loc[(phs.phen_months<4)|(phs.phen_specimens<12),'phen_equal_month']=np.nan
H=H.merge(phs,on='plant',how='left',validate='one_to_one');save(H,'plant_trait_matches.csv.gz')
f=pd.read_csv(P.parent/'forest31_resource_shift_v1/outputs/coverage31.csv')
v=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest_species_bridge.csv.gz')
assert len(f)==31 and len(v)==360 and v.bat_key.nunique()==141
rh=v.groupby('forest').rh99.first();v=v[v.guild.eq('fruit')&v.method.eq('capture')].copy()
c=d.groupby(['forest','scope','plant'],dropna=False).weight.sum().reset_index().merge(H,on='plant',how='left',validate='many_to_one')
for k in ['fleshy_confirmed','dry_confirmed','fruit_conflict']:c[k]=c[k].eq(True)
c['height_fleshy']=c.fleshy_confirmed&c.h.gt(0);c['phenology_fleshy']=c.height_fleshy&c.phen_equal_month.notna()&c.forest.isin(f[f.country.eq('Brazil')].forest)
save(c,'local_taxon_composition.csv.gz')
profiles=[];layers=[];coverage=[]
for (forest,scope),z in c.groupby(['forest','scope']):
 total=z.weight.sum();fr=z[z.fleshy_confirmed];h=z[z.height_fleshy];phh=z[z.phenology_fleshy]
 coverage.append(dict(forest=forest,scope=scope,total_weight=total,named_weight=z.loc[z.plant.notna(),'weight'].sum(),fruit_weight=fr.weight.sum(),dry_weight=z.loc[z.dry_confirmed,'weight'].sum(),height_fruit_weight=h.weight.sum(),fruit_species=fr.plant.nunique(),height_fruit_species=h.plant.nunique(),phenology_species=phh.plant.nunique(),phenology_weight=phh.weight.sum(),height_coverage=h.weight.sum()/fr.weight.sum() if len(fr) else np.nan,phenology_coverage_of_height=phh.weight.sum()/h.weight.sum() if len(h) else np.nan,fruit_height_fraction_total=h.weight.sum()/total))
 for mode,base in [('count',h),('presence',h),('phenology_subset_count',phh),('phenology_subset_unweighted',phh)]:
  if len(base)==0:continue
  w=np.ones(len(base)) if mode=='presence' else base.weight.to_numpy(float)
  if mode=='phenology_subset_count':w=w*base.phen_equal_month.to_numpy()
  if w.sum()<=0:continue
  for factor in [.6,.8,1.]:
   hval=factor*base.h.to_numpy();sd=base.sigma.to_numpy()
   for threshold,cut in [('absolute_10m',10.),('relative_half_canopy',rh.get(forest,np.nan)*.5)]:
    if not np.isfinite(cut):continue
    upper=1-ndtr((np.log(cut)-np.log(hval))/sd)
    # Both count and presence require common resolved taxa and adequate weighted height coverage.
    support=(len(h)>=5 and h.weight.sum()/fr.weight.sum()>=.5)
    profiles.append(dict(forest=forest,scope=scope,mode=mode,factor=factor,threshold=threshold,cut_m=cut,fruit_species=len(base),upper_share=float(w@upper/w.sum()),eligible=support if mode in ['count','presence'] else False))
   if factor==.8:
    bounds=[0,5,10,15,20,30,40,np.inf];prev=np.zeros(len(base))
    for lo,hi in zip(bounds,bounds[1:]):
     now=np.ones(len(base)) if np.isinf(hi) else ndtr((np.log(hi)-np.log(hval))/sd)
     layers.append(dict(forest=forest,scope=scope,mode=mode,lo_m=lo,hi_m=hi,relative_share=float(w@(now-prev)/w.sum()),resource_potential_units=float(w@(now-prev))));prev=now
A=pd.DataFrame(profiles);C=pd.DataFrame(coverage);save(A,'profiles.csv');save(C,'inventory_coverage.csv');save(pd.DataFrame(layers),'vertical_profiles.csv')
reg=pd.read_csv(P.parent/'forest31_plant_potential_v1/outputs/resource_potential_profiles.csv.gz')
reg=reg[reg.panel.eq('presence_union_15km')&reg['mode'].eq('annual_unweighted')&reg.eligible]
exact='named_forest_historical'
F=[];Z=[];B=[];Pairs=[];rng=np.random.default_rng(20261229)
def keep(z):return z[z.groupby('bat_key').forest.transform('nunique').ge(2)].copy()
def fit(z,x,ctrl,counts=None):
 if len(z)<4:return np.nan
 forests=z.forest.to_numpy();w=np.ones(len(z)) if counts is None else np.array([counts.get(f,0) for f in forests],float)
 species=z.bat_key.to_numpy();mask=w>0
 forest_count={sp:len(set(forests[mask&(species==sp)])) for sp in np.unique(species)}
 mask=mask&np.array([forest_count[sp]>=2 for sp in species])
 if mask.sum()<4 or len(set(forests[mask]))<2:return np.nan
 species=species[mask];w=w[mask]
 X=(species[:,None]==np.unique(species)[None,:]).astype(float);w=w/(X@(X.T@w))
 if ctrl:X=np.column_stack([X,z[ctrl].to_numpy(float)[mask,:]])
 q=np.sqrt(w);Y=z[[x,'upper_share']].to_numpy()[mask,:];R=Y-X@np.linalg.lstsq(X*q[:,None],Y*q[:,None],rcond=None)[0]
 den=np.sum(w*R[:,0]**2);return float(np.sum(w*R[:,0]*R[:,1])/den) if den>1e-10 else np.nan
for threshold in A.threshold.unique():
 for factor in [.6,.8,1.]:
  a=A[A.eligible&A.factor.eq(factor)&A.threshold.eq(threshold)&A['mode'].isin(['count','presence'])]
  ar=reg[reg.fruit_position_factor.eq(factor)&reg.threshold.eq(threshold)][['forest','upper_share_potential']].rename(columns={'upper_share_potential':'regional15'})
  for scope,sel in [('primary',a.scope.eq(exact)),('adjacent_sensitivity',a.scope.isin([exact,'adjacent_forest'])),('partial_sensitivity',a.scope.isin([exact,'named_partial_inventory']))]:
   p=a[sel].pivot(index='forest',columns='mode',values='upper_share').reset_index().merge(ar,on='forest',validate='one_to_one')
   if not {'count','presence'}.issubset(p.columns):continue
   z=keep(v.merge(p,on='forest',validate='many_to_one').dropna(subset=['count','presence','regional15','rh99','upper_pavd_share']))
   for _,t in z.iterrows():Z.append(dict(scope=scope,threshold=threshold,factor=factor,forest=t.forest,bat_key=t.bat_key,observed_upper=t.upper_share,count=t['count'],presence=t.presence,regional15=t.regional15,rh99=t.rh99,upper_pavd_share=t.upper_pavd_share))
   if threshold=='absolute_10m' and factor==.8 and scope=='primary':
    for bat,q in z.groupby('bat_key'):
     for i in range(len(q)):
      for j in range(i+1,len(q)):
       x,y=q.iloc[i],q.iloc[j];Pairs.append(dict(bat_key=bat,forest_a=x.forest,forest_b=y.forest,observed_delta=y.upper_share-x.upper_share,count_delta=y['count']-x['count'],presence_delta=y.presence-x.presence,regional15_delta=y.regional15-x.regional15))
   for ctrl in [[],['rh99'],['rh99','upper_pavd_share']]:
    for x in ['count','presence','regional15']:
     beta=fit(z,x,ctrl);loo=[fit(z[z.forest.ne(k)],x,ctrl) for k in z.forest.unique()];loo=[k for k in loo if np.isfinite(k)]
     F.append(dict(scope=scope,threshold=threshold,factor=factor,controls='+'.join(ctrl),model=x,rows=len(z),species=z.bat_key.nunique(),forests=z.forest.nunique(),beta=beta,leave_one_forest_n=len(loo),loo_min=min(loo,default=np.nan),loo_max=max(loo,default=np.nan)))
    if scope=='primary' and threshold=='absolute_10m' and factor==.8 and len(ctrl)==2:
     forests=z.forest.unique()
     for b in range(500):
      cnt=pd.Series(rng.choice(forests,len(forests),replace=True)).value_counts().to_dict()
      B.append(dict(rep=b,distinct_forests=len(cnt),**{x:fit(z,x,ctrl,cnt) if len(cnt)>=4 else np.nan for x in ['count','presence','regional15']}))
save(pd.DataFrame(F),'within_species_results.csv');save(pd.DataFrame(Z),'within_species_membership.csv.gz');save(pd.DataFrame(Pairs),'within_species_pairs.csv');save(pd.DataFrame(B),'forest_bootstrap.csv')
q=f[['forest','country','region','eligible_rows','eligible_species']].merge(C,on='forest',how='left',validate='one_to_one');save(q,'coverage31.csv')
assert len(q)==31
summary=dict(frame_forests=31,bridge_rows=360,bridge_species=141,exact_named_forests=int(C.scope.eq(exact).sum()),exact_named_stems=int(C.loc[C.scope.eq(exact),'total_weight'].sum()),new_exact_named_stems=2384,adjacent_stems=1992,partial_forests=int(C.scope.eq('named_partial_inventory').sum()),phenology_same_period_forests=0,direct_fruit_amount_forests=0)
(O/'summary.json').write_text(json.dumps(summary,indent=2))
print(C.to_string(index=False));print(pd.DataFrame(F).query("scope=='primary' and threshold=='absolute_10m' and factor==0.8").to_string(index=False));print(pd.DataFrame(B).quantile([.025,.5,.975]))
