from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent
d=pd.read_csv(P/'macro_dyads.csv');q=pd.read_csv(P/'diet_pair_sources.csv');v=pd.read_csv(P/'vertical_profiles.csv')
d=d[d.guild.eq('fruit')&d.method.eq('capture')].copy()
def summary(x,label):
 rr=[]
 for fore,g in x.groupby('forest'):
  if len(g)>=3 and g.food_sep.nunique()>1 and g.height_sep.nunique()>1:
   rr.append(spearmanr(g.food_sep,g.height_sep).statistic)
 return [label,len(rr),len(x),sum(np.array(rr)>0),np.mean(rr) if len(rr) else np.nan,np.median(rr) if len(rr) else np.nan]
s=[summary(d,'all'),summary(d[d.genus1.ne(d.genus2)],'different genus'),summary(d[d.genus1.eq(d.genus2)],'same genus')]
for n in [10,20]:
 s.append(summary(d[d.n1.ge(n)&d.n2.ge(n)],f'both bats n>={n}'))
for n in [5,8]:
 f=q[q.richness1.ge(n)&q.richness2.ge(n)].groupby(['guild','bat1','bat2']).food_sep.median().reset_index()
 x=d.drop(columns='food_sep').merge(f,on=['guild','bat1','bat2'])
 s.append(summary(x,f'both diet lists >={n} genera'))
for n in [2,3]:
 s.append(summary(d[d.diet_units.ge(n)],f'>={n} separate diet units'))
pd.DataFrame(s,columns=['panel','eligible_forests','dyads_all','positive_forests','mean_rho','median_rho']).to_csv(P/'macro_sensitivity.csv',index=False)
# Control forest and genus-pair, and test mass/wing differences on common trait cohort. Effect is descriptive and not a p value.
d['genus_pair']=['|'.join(sorted([a,b])) for a,b in zip(d.genus1,d.genus2)]
fs=['mass_g','digit3_over_digit5','aspect_ratio','wing_loading_N_m2','peak_frequency_khz']
for n,x in [('1','bat1'),('2','bat2')]:
 t=v[['method','forest','bat']+fs].rename(columns={'bat':x,**{f:f+n for f in fs}})
 d=d.merge(t,on=['method','forest',x],validate='many_to_one')
for f in fs:
 a,b=d[f+'1'],d[f+'2'];d['diff_'+f]=abs(np.log(a.where(a>0))-np.log(b.where(b>0)))
def fit(a,ctrl,traits):
 g=a.copy();cols=['food_sep']+traits
 g=g.dropna(subset=cols+['height_sep'])
 # equal forest contributions, fixed intercepts for every forest; optionally every unordered pair of genera
 w=1/g.groupby('forest').forest.transform('size').to_numpy()
 Z=[np.ones((len(g),1)),g[cols].to_numpy(),pd.get_dummies(g.forest,drop_first=True,dtype=float).to_numpy()]
 if ctrl:Z.append(pd.get_dummies(g.genus_pair,drop_first=True,dtype=float).to_numpy())
 X=np.column_stack(Z);sw=np.sqrt(w)
 # estimate slope using residualized food distance to verify estimability
 others=np.delete(X,1,axis=1);res=X[:,1]*sw-others*sw[:,None]@np.linalg.lstsq(others*sw[:,None],X[:,1]*sw,rcond=None)[0]
 if np.linalg.norm(res)<1e-8:return len(g),g.forest.nunique(),np.nan,np.nan
 coef=np.linalg.lstsq(X*sw[:,None],g.height_sep.to_numpy()*sw,rcond=None)[0][1]
 return len(g),g.forest.nunique(),coef,np.sqrt(np.sum(res**2)/w.sum())
rows=[]
for scope,cols in [('all diets',[]),('mass+digits',['diff_mass_g','diff_digit3_over_digit5']),('mass+AR+WL',['diff_mass_g','diff_aspect_ratio','diff_wing_loading_N_m2']),('mass+AR+WL+acoustic',['diff_mass_g','diff_aspect_ratio','diff_wing_loading_N_m2','diff_peak_frequency_khz'])]:
 cohort=d.dropna(subset=cols)
 for ctrl,tr in [(False,[]),(True,[]),(True,cols)]:
  if not cols and tr:continue
  if not cols and ctrl and rows and rows[-1][0]==scope and rows[-1][1]=='forest+genus_pair':continue
  n,k,b,sd=fit(cohort,ctrl,tr)
  dele=[fit(cohort[cohort.forest.ne(f)],ctrl,tr)[2] for f in cohort.forest.unique()]
  gen=[fit(cohort[cohort.genus1.ne(f)&cohort.genus2.ne(f)],ctrl,tr)[2] for f in set(cohort.genus1)|set(cohort.genus2)]
  rows.append([scope,'forest+genus_pair'+('+traits' if tr else '') if ctrl else 'forest',n,k,b,sd,np.nanmin(dele),np.nanmax(dele),np.nanmin(gen),np.nanmax(gen)])
pd.DataFrame(rows,columns=['cohort','controls','dyads','forests','slope','residual_diet_sd','delete_forest_min','delete_forest_max','delete_genus_min','delete_genus_max']).drop_duplicates().to_csv(P/'macro_controlled_associations.csv',index=False)
print(pd.read_csv(P/'macro_sensitivity.csv').to_string(index=False));print(pd.read_csv(P/'macro_controlled_associations.csv').to_string(index=False))
# Named ecological examples: repeated genus contrasts, within-landscape means,
# not selected for sign; list all genus pairs observed in >=3 landscapes.
p=pd.read_csv(P/'macro_dyads.csv')
p=p[p.guild.eq('fruit')&p.method.eq('capture')&p.genus1.ne(p.genus2)].copy()
p['g1']=[min(x,y) for x,y in zip(p.genus1,p.genus2)]
p['g2']=[max(x,y) for x,y in zip(p.genus1,p.genus2)]
p['signed_height']=np.where(p.genus1.eq(p.g1),p.y1-p.y2,p.y2-p.y1)
z=p.groupby(['g1','g2','forest']).agg(delta=('signed_height','mean'),food=('food_sep','mean'),pairs=('bat1','size')).reset_index()
z=z.groupby(['g1','g2']).agg(forests=('forest','size'),mean_signed_upper_diff=('delta','mean'),positive=('delta',lambda x:sum(x>0)),negative=('delta',lambda x:sum(x<0)),mean_diet_jaccard=('food','mean'),dyads=('pairs','sum')).reset_index()
z=z[z.forests.ge(3)].sort_values(['forests','g1','g2'],ascending=[False,True,True])
z.to_csv(P/'repeated_genus_contrasts.csv',index=False)
# observed study-genus incidence (not consumption mass), equal each study x bat.
b=pd.read_csv(P/'diet_genus_lists.csv')
b=b[b.guild.eq('fruit')].merge(v[['bat','genus']].drop_duplicates(),on='bat')
c0=b[['genus','bat','unit']].drop_duplicates().groupby('genus').size()
c=b.groupby(['genus','prey_genus']).size().reset_index(name='list_incidence')
c['eligible_bat_study_lists']=c.genus.map(c0);c['share_lists']=c.list_incidence/c.eligible_bat_study_lists
c.sort_values(['genus','share_lists'],ascending=[True,False]).to_csv(P/'fruit_genus_food_incidence.csv',index=False)
