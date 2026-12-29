from common import *
s=pd.read_csv(OUT/'species_models.csv.gz')
p=pd.read_csv(OUT/'pair_models.csv.gz')
pm=pd.read_csv(OUT/'pair_memberships.csv.gz')
v=pd.read_csv(OUT/'vertical_models.csv.gz')
vm=pd.read_csv(OUT/'vertical_memberships.csv.gz')
vs=pd.read_csv(OUT/'three_axis_support.csv')
tr=pd.read_csv(OUT/'tree_sensitivity.csv.gz')
tcheck=pd.read_csv(OUT/'tree_checks.csv')
g=pd.read_csv(OUT/'geography_models.csv')
a=pd.read_csv(OUT/'acoustic_species_models.csv.gz')
assert len(M)==1476 and M.index.is_unique and len(COMMON)==114 and len(Q)==98
assert (Q[['digit3_mm','digit5_mm','peak_frequency_khz','mass_g']]>0).all().all()
for k,h in pm.groupby(['scenario','subset_guild','panel']):
 assert not set(h.a)&set(h.b) and h.a.is_unique and h.b.is_unique,k
 assert all(Q.loc[x,'gg']==Q.loc[y,'gg'] for x,y in zip(h.a,h.b)),k
 if k[0].endswith('35'):assert h.fine_dist.le(.35+1e-8).all()
 if k[0].endswith('25'):assert h.fine_dist.le(.25+1e-8).all()
assert not p[(p.scenario.isin(['fine_similar35','fine_similar25'])) & p.domain.eq('food')].shape[0]
vp=pd.read_csv(OUT/'vertical_pair_memberships.csv.gz')
for k,h in vp.groupby(['scenario','method','threshold','panel']):
 assert h.a.is_unique and h.b.is_unique and not set(h.a)&set(h.b)
 assert all(Q.loc[x,'gg']==Q.loc[y,'gg'] for x,y in zip(h.a,h.b))
 assert h.forests.ge(1).all()
for k,h in vm.groupby(['panel','method','threshold','group','adjust','scenario','guild','size']):
 assert h.n.ge(k[2]).all() and h.groupby('local_group').bat.nunique().ge(2).all()
 assert not h.duplicated(['unit','bat']).any()
 assert h.upper_share.between(0,1).all()
 for j,hh in h.groupby('local_group'):assert hh.unit.nunique()==1 and hh.forest.nunique()==1
for t in [s,p,v,a]:
 h=t[t.status.eq('ok')];assert h.partial_all.between(-1e-8,1+1e-8).all();assert h.df.ge(5).all()
assert v[v.status.eq('ok')].contrast_rank.ge(v[v.status.eq('ok')]['rank']+5).all()
primary=s.query("scenario=='atlas_strict' and group=='gg' and domain=='climate_center' and guild=='all' and method=='PGLS0.9'").iloc[0]
assert primary.species==62 and primary.genera==20 and primary.partial_DIII>primary.partial_DV>primary.partial_peak
f=s.query("scenario=='fine' and panel=='batbase_arthropod_order' and group=='gg' and adjust=='climate' and domain=='food' and method=='PGLS0.9'").iloc[0]
assert f.species==22 and f.status=='ok'
a5=a.query("traitset=='full5' and panel=='atlas' and domain=='climate_center' and method=='PGLS0.9' and guild=='all'").iloc[0]
assert a5.species==32
assert not vs.status.eq('ok').any()
assert tcheck.total_trees.iloc[0]==1000 and tcheck.sampled_trees.iloc[0]==20 and tcheck.max_abs_error_parent.iloc[0]<1e-9
assert tr.tree_index.nunique()==20 and len(tr)==300
u=tr.query("scenario=='full_genus' and domain=='climate_center'")
assert u.beta_DIII_bio1_q50.gt(0).all() and u.beta_DV_bio1_q50.lt(0).all()
h=g.query("domain=='climate_center' and method=='PGLS0.9' and scenario.str.startswith('same_realm')",engine='python')
assert h.species.nunique()==1 and h.species.iloc[0]==35
assert len(pd.read_csv(OUT/'same_study_overlap.csv'))>=4
print('PASS 1476-key universe, positive complete measurements, disjoint nearest pairs, localized contrast rank and effort, source gates, full acoustic block and 20-tree verification')
