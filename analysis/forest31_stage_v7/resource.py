import numpy as np,pandas as pd
from pathlib import Path
P=Path('../forest31_stage_v5/inputs');V=Path('../forest31_stage_v6')
r=pd.read_csv('../../database/tables/resources.csv.gz').query("site=='Apennines' and kind=='insects in traps'")
r['prey']=r.taxon.str.lower();r['layer']=r.layer.replace({'ground':'lower','canopy':'upper'})
a=pd.read_csv(P/'apennines_family_counts.csv').drop_duplicates(['unit','layer'])[['project','forest','unit','layer','height_m']]
d=r.drop(columns='unit').rename(columns={'plot':'unit','value':'n'}).merge(a,validate='m:1')
assert len(d)==920 and d.n.sum()==1123
h=pd.read_csv(V/'height.csv.gz');keys=['project','forest','unit','height_m','layer']
x=pd.concat([d[keys+['prey','n']],h[keys+['prey','n']]]).merge(pd.read_csv('span.csv'),how='left').merge(pd.read_csv('extra.csv'),how='left',validate='m:1')
x['mid']=(x.low+x.high)/2
x.to_csv('height_species.csv',index=False)
x.groupby('project').apply(lambda v:pd.Series(dict(total=v.n.sum(),span_n=v[v.mid.notna()].n.sum(),rank_n=v[v.rank_size.notna()].n.sum(),span_taxa=v[v.mid.notna()].prey.nunique())),include_groups=False).to_csv('coverage.csv')
out=[]
for metric,cut in [('mid',25),('mid',30),('mid',35),('low',30),('high',30),('rank_size',.5)]:
 y=x.dropna(subset=[metric]).copy();y['big']=y.n*(y[metric]>=cut)
 s=y.groupby(keys)[['n','big']].sum().reset_index();s['small']=s.n-s.big
 out.append(s.assign(metric=metric,cut=cut))
pd.concat(out).to_csv('size_counts.csv',index=False)
u=pd.read_csv('height_counts.csv.gz').query("rank=='family'").merge(pd.read_csv('family.csv'),how='left',on=['order','family'])
u['mapped']=u['count'].where(u.taxa>=5,0);u['expected_large']=u.mapped*u.fraction.fillna(0)
u.groupby(['project','forest','unit','protocol','height_m','layer','effort'],dropna=False)[['count','mapped','expected_large']].sum().to_csv('external_scenarios.csv')
u.groupby('project')[['count','mapped','expected_large']].sum().to_csv('external_support.csv')
f=pd.read_csv(P/'forest_rows.csv.gz').groupby('landscape_id').method.agg(lambda x:'+'.join(sorted(set(x)))).reset_index()
assert len(f)==31
f['span_taxa']=np.where(f.landscape_id=='Apennines',d.prey.isin(x[x.mid.notna()].prey).groupby(d.prey).max().sum(),np.nan)
f['local_size_data']=np.where(f.span_taxa.notna(),'species count x reference span','unmatched in this release')
f.to_csv('registry.csv',index=False)
