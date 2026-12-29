from pathlib import Path
from itertools import combinations, permutations
import re, json, hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr, rankdata
from scipy.special import expit
P=Path(__file__).resolve().parent; R=P.parents[1]; A=P.parent
rng=np.random.default_rng(29122026)
def save(d,n): d.to_csv(P/n,index=False)
def cor(x,y):
 if len(x)<3 or np.ptp(x)==0 or np.ptp(y)==0:return np.nan
 return float(spearmanr(x,y).statistic)
def genus(s):
 s=str(s).replace('_',' ').strip()
 m=re.match(r'^([A-Z][a-z]+)\b',s)
 if not m:return None
 v=m[1]
 if v.lower() in ['unknown','unidentified','unassigned','other','undet','indet','insect','arthropod','plant','pollen','fruit','seeds'] or v.lower().endswith(('idae','inae','aceae','ales','ptera')):return None
 return v
# canonical panel gates
z=pd.read_csv(R/'database/tables/layer_records.csv.gz',low_memory=False)
z=z[(z.tier=='A')&z.primary_representation.eq(1)&z.n_layers.eq(2)&z['count'].notna()&z.effort.gt(0)&z.accepted_key.notna()&z.layer.isin(['upper','lower'])].copy()
z=z[~z.concept_key.str.contains('sensu',na=False)&~((z.landscape_id=='Paracou')&(z.accepted_key=='micronycteris_minuta'))]
# When a landscape/method has pooled and other panels, retain pooled only conservatively; their independence is not established.
haspool=set(zip(z.loc[z.panel.eq('pooled'),'method'],z.loc[z.panel.eq('pooled'),'landscape_id']))
excl=z.apply(lambda r:(r.method,r.landscape_id) in haspool and r.panel!='pooled',axis=1)
save(z.loc[excl,['source_id','landscape_id','panel','record_id']],'excluded_overlapping_panels.csv')
z=z[~excl].copy()
k=['method','landscape_id','source_id','panel','station','period','accepted_key']
for c in k:z[c]=z[c].fillna('')
assert not z.duplicated(k+['layer']).any()
z['rate']=z['count']/z.effort
d=z.pivot(index=k,columns='layer',values=['count','rate']).dropna().groupby(level=['method','landscape_id','accepted_key']).sum().reset_index()
d.columns=[i if not j else i+'_'+j for i,j in d.columns]
d['n']=d.count_lower+d.count_upper
d=d[d.n.ge(5)].copy(); d['y']=d.rate_upper/(d.rate_upper+d.rate_lower)
t=pd.read_csv(R/'database/tables/traits.csv.gz');s=pd.read_csv(R/'database/tables/species.csv.gz')
t=t.merge(s[['accepted_key','genus','family']],on='accepted_key',validate='one_to_one')
d=d.merge(t[['accepted_key','genus','family','diet_invertebrate_pct','diet_fruit_pct','mass_g','peak_frequency_khz','aspect_ratio','wing_loading_N_m2','digit3_over_digit5']],on='accepted_key')
d['guild']=np.where(d.diet_invertebrate_pct.ge(50)&d.diet_fruit_pct.lt(50),'insect',np.where(d.diet_fruit_pct.ge(50)&d.diet_invertebrate_pct.lt(50),'fruit','other'))
d=d[d.guild.ne('other')].rename(columns={'landscape_id':'forest','accepted_key':'bat'})
save(d,'vertical_profiles.csv')
# independent diet source units; no fitted traits; only published observed links
f=pd.read_csv(R/'database/tables/food_links.csv.gz',low_memory=False)
plants=['seed-dispersal networks (B64C)','seed-dispersal networks, sites outside the earlier list (Fricke and Svenning)','NeoBat interactions','doi:10.1002/oik.11609','itaya_food_appendix4.csv']
a=f[f.source.isin(plants)&f.food_kind.str.startswith('plant')&f.study.notna()].copy();a['guild']='fruit'
b=f[f.food_kind.eq('pest insect, DNA extraction from faeces')&f.study.notna()].copy();b['guild']='insect'
a=pd.concat([a,b],ignore_index=True)
a['prey_genus']=a.food.map(genus)
a['unit']=a.source.fillna('')+'|'+a.study.fillna('')+'|'+a.locality.fillna('')+'|'+a.country.fillna('')
a=a[a.prey_genus.notna()&a.accepted_key.notna()].drop_duplicates(['guild','unit','accepted_key','prey_genus'])
a=a.rename(columns={'accepted_key':'bat'})
a=a[a.groupby(['guild','unit','bat']).prey_genus.transform('size').ge(3)]
save(a[['guild','unit','bat','prey_genus']],'diet_genus_lists.csv')
rows=[]
for (guild,unit),g in a.groupby(['guild','unit']):
 sets={key:set(x.prey_genus) for key,x in g.groupby('bat')}
 for x,y in combinations(sorted(sets),2):
  v,w=sets[x],sets[y];rows.append((guild,unit,x,y,len(v),len(w),1-len(v&w)/len(v|w)))
q=pd.DataFrame(rows,columns=['guild','unit','bat1','bat2','richness1','richness2','food_sep'])
save(q,'diet_pair_sources.csv')
qp=q.groupby(['guild','bat1','bat2']).agg(food_sep=('food_sep','median'),diet_units=('unit','nunique')).reset_index()
pairs=[]
for (m,fore,guild),g in d.groupby(['method','forest','guild']):
 for x,y in combinations(sorted(g.bat),2):
  v,w=g.set_index('bat').loc[[x,y]].to_dict('records')
  pairs.append([m,fore,guild,x,y,v['genus'],w['genus'],v['n'],w['n'],v['y'],w['y'],abs(v['y']-w['y'])])
pairs=pd.DataFrame(pairs,columns=['method','forest','guild','bat1','bat2','genus1','genus2','n1','n2','y1','y2','height_sep'])
pairs=pairs.merge(qp,on=['guild','bat1','bat2'],validate='many_to_one')
save(pairs,'macro_dyads.csv')
def forest_cor(pairs):
 out=[]
 for (method,forest,guild),g in pairs.groupby(['method','forest','guild']):
  bats=len(set(g.bat1)|set(g.bat2))
  if len(g)<3 or bats<3:continue
  r=cor(g.food_sep,g.height_sep)
  if np.isfinite(r):out.append([method,forest,guild,len(g),bats,r])
 return pd.DataFrame(out,columns=['method','forest','guild','dyads','bats','rho'])
F=forest_cor(pairs);save(F,'macro_forest_associations.csv')
summ=[]
for (m,guild),x in F.groupby(['method','guild']):
 a0=pairs[(pairs.method==m)&(pairs.guild==guild)&pairs.forest.isin(x.forest)]
 rm=[v.rho.mean() for name in x.forest for v in [x[x.forest.ne(name)]] if len(v)]
 rg=[]
 for gen in sorted(set(a0.genus1)|set(a0.genus2)):
  fs=forest_cor(a0[~a0.genus1.eq(gen)&~a0.genus2.eq(gen)])
  if len(fs):rg.append(fs.rho.mean())
 summ.append([m,guild,len(x),int(x.dyads.sum()),len(set(a0.bat1)|set(a0.bat2)),int(x.rho.gt(0).sum()),x.rho.mean(),x.rho.median(),min(rm,default=np.nan),max(rm,default=np.nan),min(rg,default=np.nan),max(rg,default=np.nan)])
save(pd.DataFrame(summ,columns=['method','guild','forests','dyads','bats','positive_forests','mean_rho','median_rho','delete_forest_min','delete_forest_max','delete_genus_min','delete_genus_max']),'macro_summary.csv')
# local fruit diet association only; genus list and same location; no duplicate source
loc=[];out=[]
for forest,locname in [('SaltoMorato','Salto Morato'),('Rio_Itaya','Itaya, Peru')]:
 h=d[(d.forest==forest)&(d.method=='capture')&(d.guild=='fruit')]
 p=q[(q.guild=='fruit')&q.unit.str.contains(locname,regex=False)]
 assert p.unit.nunique()<=1
 j=p.merge(h[['bat','y','n']],left_on='bat1',right_on='bat').drop(columns='bat').rename(columns={'y':'y1','n':'n1'})
 j=j.merge(h[['bat','y','n']],left_on='bat2',right_on='bat').drop(columns='bat').rename(columns={'y':'y2','n':'n2'})
 j['height_sep']=abs(j.y1-j.y2);j['forest']=forest;loc.append(j)
 bats=sorted(set(j.bat1)|set(j.bat2)); v=h.set_index('bat').loc[bats,'y'].to_numpy();ix={b:i for i,b in enumerate(bats)}
 u=j.bat1.map(ix).to_numpy();w=j.bat2.map(ix).to_numpy();obs=cor(j.food_sep,j.height_sep);null=[]
 if len(j)>=3:
  # Exact permutation of species labels, vectorized Spearman ranks.
  vv=np.array(list(permutations(v)))
  a0=rankdata(j.food_sep); a0-=a0.mean()
  br=rankdata(abs(vv[:,u]-vv[:,w]),axis=1);br-=br.mean(axis=1,keepdims=True)
  null=(br@a0)/(np.linalg.norm(br,axis=1)*np.linalg.norm(a0))
  pval=np.mean(abs(null)>=abs(obs)-1e-12) if np.isfinite(obs) else np.nan
 else:pval=np.nan
 out.append([forest,len(bats),len(j),obs,pval])
save(pd.concat(loc,ignore_index=True),'local_fruit_pairs.csv')
save(pd.DataFrame(out,columns=['forest','bats','dyads','rho','permutation_p_two_sided']),'local_fruit_summary.csv')
# resources: pair-wise guild differences of actual acoustic share and measured masked resource shares
g=pd.read_csv(A/'accessible_prey_transfer_v1/cross_forest_cases.csv')
r=[]
for (land,unit),x in g.groupby(['landscape','unit']):
 a=x.set_index('group')
 for i,j in combinations(sorted(a.index),2):
  x1,x2=a.loc[i],a.loc[j]
  r.append([land,unit,i+'|'+j,x1.y-x2.y,expit(x1.own)-expit(x2.own)])
r=pd.DataFrame(r,columns=['forest','unit','guild_pair','delta_y','delta_food'])
save(r,'paired_guild_differences.csv')
# temporal difference same plot; paired comparison across Swiss years; bootstrap whole plots
s=r[r.forest.eq('Switzerland')].copy();s[['plot','year']]=s.unit.str.rsplit('_',n=1,expand=True)
p=s.pivot(index=['plot','guild_pair'],columns='year',values=['delta_y','delta_food']).dropna()
p=pd.DataFrame({'dy':p[('delta_y','2024')]-p[('delta_y','2023')],'dx':p[('delta_food','2024')]-p[('delta_food','2023')]}).reset_index()
save(p,'swiss_temporal_changes.csv')
def slope(g,x,y):
 a=g[x]-g.groupby('guild_pair')[x].transform('mean'); b=g[y]-g.groupby('guild_pair')[y].transform('mean')
 return float(np.dot(a,b)/np.dot(a,a)) if np.dot(a,a)>0 else np.nan
def boot(g,cluster,x,y):
 groups=[z for _,z in g.groupby(cluster)]
 obs=slope(g,x,y);boots=[]
 for _ in range(1999):
  z=pd.concat([groups[i] for i in rng.integers(0,len(groups),len(groups))],ignore_index=True)
  boots.append(slope(z,x,y))
 return obs,*np.nanquantile(boots,[.025,.975])
res=[]
for forest,gg in r.groupby('forest'):
 gg=gg.copy();gg['plot']=gg.unit.str.rsplit('_',n=1).str[0] if forest=='Switzerland' else gg.unit
 res.append([forest,'spatial_cross_section',gg['plot'].nunique(),len(gg),gg.delta_food.std(),*boot(gg,'plot','delta_food','delta_y')])
res.append(['Switzerland','within_plot_year_change',p['plot'].nunique(),len(p),p.dx.std(),*boot(p,'plot','dx','dy')])
save(pd.DataFrame(res,columns=['forest','comparison','plots','pair_rows','resource_contrast_sd','slope','ci_low','ci_high']),'paired_resource_associations.csv')
# resource compositional turnover beyond count sampling, family level, separate protocols
h=pd.read_csv(A/'vertical_resource_transfer_v1/height_counts.csv.gz')
h=h[h['rank'].eq('family')&h.layer.isin(['upper','lower'])]
rows=[]
for k,v in h.groupby(['project','forest','protocol','unit']):
 tab=v.pivot_table(index=['order','family'],columns='layer',values='count',aggfunc='sum',fill_value=0).reindex(columns=['lower','upper'],fill_value=0)
 if len(tab)<3 or (tab.sum()<10).any():continue
 assert np.allclose(tab,tab.astype(int))
 l,u=tab.lower.to_numpy(int),tab.upper.to_numpy(int);n=l+u
 obs=.5*np.abs(l/l.sum()-u/u.sum()).sum()
 null_l=rng.multivariate_hypergeometric(n,l.sum(),size=999);null_u=n-null_l
 null=.5*np.abs(null_l/l.sum()-null_u/u.sum()).sum(axis=1)
 rows.append([*k,len(n),l.sum(),u.sum(),obs,null.mean(),obs-null.mean(),(1+sum(null>=obs))/1000])
D=pd.DataFrame(rows,columns=['project','forest','protocol','unit','families','lower','upper','turnover','null_mean','excess','null_p'])
save(D,'resource_turnover_units.csv')
S=D.groupby(['project','forest','protocol']).agg(units=('unit','size'),lower=('lower','sum'),upper=('upper','sum'),median_turnover=('turnover','median'),median_excess=('excess','median'),positive=('excess',lambda x:sum(x>0)),null_p_lt05=('null_p',lambda x:sum(x<.05))).reset_index()
save(S,'resource_turnover_summary.csv')
inputs=['database/tables/'+f for f in ['layer_records.csv.gz','traits.csv.gz','species.csv.gz','food_links.csv.gz']]+['analysis/accessible_prey_transfer_v1/cross_forest_cases.csv','analysis/vertical_resource_transfer_v1/height_counts.csv.gz']
(P/'PARENT_SHA256SUMS').write_text(''.join(f'{hashlib.sha256((R/f).read_bytes()).hexdigest()}  {f}\n' for f in inputs))
for file in ['macro_summary.csv','macro_forest_associations.csv','local_fruit_summary.csv','paired_resource_associations.csv','resource_turnover_summary.csv']:
 print(file);print(pd.read_csv(P/file).to_string(index=False))
print('VERTICAL',d.groupby(['method','guild']).agg(forests=('forest','nunique'),bats=('bat','nunique'),records=('bat','size'),counts=('n','sum')).to_string())
print('PAIRS',len(pairs),'unique dyads',pairs[['guild','bat1','bat2']].drop_duplicates().shape[0], 'diet sources',q.unit.nunique())
