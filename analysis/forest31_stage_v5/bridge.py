from pathlib import Path
import pandas as pd,numpy as np,zipfile,itertools,sys,re
P=Path(__file__).resolve().parent;I=P/'inputs';O=P/'outputs';R=P.parents[1]
def read(f):return pd.read_csv(f)
# Family membership only; no imputation from genus. Exact names and order, conflicting source families omitted.
F=I/'matched_family_diets.csv.gz'
if not F.exists():
 d=read(I/'named_diet_links.csv.gz')
 c=read(I/'canfly_species.csv')[['prey','order','family']];b=read(I/'leptraits_species.csv.gz')[['prey','order','family']]
 z=zipfile.ZipFile(P.parents[2]/'artifacts/interaction_v1/logghe_dwca.zip')
 t=pd.read_csv(z.open('taxon.txt'),sep='\t');t['prey']=t.scientificName.str.extract(r'^([A-Z][a-z]+ [a-z]+(?:-[a-z]+)?)')[0].str.lower()
 j=read(I/'jinan_incidence.csv.gz');j=j[j.prey.notna()&j.family.notna()&j.alternate_family.eq(j.family)&j.alternate_order.eq(j.order)&j.alternate_prey.eq(j.prey)] # only verified concordant env assignments; no group-to-species inference
 t=pd.concat([t[['prey','order','family']],c,b,j[['prey','order','family']]]).dropna().drop_duplicates()
 t=t[~t.duplicated(['prey','order'],keep=False)]
 d=d.merge(t,on=['prey','order']);d.to_csv(F,index=False,compression={'method':'gzip','mtime':0})
q=read(F)
# Local paired resources from source already integrated in former PR165. Freeze exact count rows.
if not (I/'apennines_family_counts.csv').exists():
 h=read(R/'analysis/vertical_resource_transfer_v1/height_counts.csv.gz');h=h[(h.project=='Apennines')&(h['rank']=='family')];h.to_csv(I/'apennines_family_counts.csv',index=False)
h=read(I/'apennines_family_counts.csv')
l=read(I/'apennines_bats.csv')
families=h[['order','family']].drop_duplicates().sort_values(['order','family']);orders=sorted(families.order.unique()); 
L=read(I/'named_diet_links.csv.gz'); projections=[];audit=[]
for ba,obs in l.groupby('bat'):
 o=L[L.bat.eq(ba)];d=q[q.bat.eq(ba)]
 n=o.prey.nunique();matched=d.prey.nunique(); 
 if n<3 or matched<3:continue
 counts=d.drop_duplicates(['order','family','prey']).groupby(['order','family']).prey.nunique()
 k=families.copy();k['count']=[counts.get((r.order,r.family),0) for r in k.itertuples()]
 no=o[o.order.isin(orders)].drop_duplicates(['order','prey']).groupby('order').prey.nunique()
 overlap=k['count'].sum(); n_represented_orders=len(set(no.index))
 audit.append([ba,n,matched,overlap,n_represented_orders])
 if overlap<3 or n_represented_orders<2:continue
 for alpha in [.5,1.,2.]:
  w={o:(no.get(o,0)+alpha) for o in orders};k['order_weight']=k.order.map(w);k['family_within']=(k['count']+alpha)/k.groupby('order')['count'].transform(lambda a:a.sum()+alpha*len(a))*k.groupby('order')['count'].transform('size')
  g=h.merge(k,on=['order','family']);
  for arm,col in [('unweighted',None),('order','order_weight'),('family','order_weight')]:
   g['v']=g['count_x'] if 'count_x' in g else g['count']
   if col:g.v=g.v*g[col]
   if arm=='family':g.v=g.v*g.family_within
   p=g.groupby(['unit','layer']).v.sum().unstack();p['projected_upper']=p.upper/(p.upper+p.lower)
   for r in obs.itertuples():
    if r.Plot in p.index and np.isfinite(p.loc[r.Plot,'projected_upper']):
     projections.append([ba,r.Plot,r.n,r.y,arm,alpha,p.loc[r.Plot,'projected_upper'],n,matched,overlap])
a=pd.DataFrame(projections,columns=['bat','plot','passes','observed_upper','arm','alpha','projected_upper','diet_taxa','family_matched','resource_family_matched']);a.to_csv(O/'apennines_family_resource_projection.csv',index=False)
pd.DataFrame(audit,columns=['bat','diet_taxa','family_matched','resource_family_matched','represented_orders']).to_csv(O/'apennines_family_support.csv',index=False)
out=[]
for (alpha,arm),z in a.groupby(['alpha','arm']):
 z=z[z.groupby('plot').bat.transform('size')>=2].copy()
 if z.empty:continue
 x=z.projected_upper-z.groupby('plot').projected_upper.transform('mean');y=z.observed_upper-z.groupby('plot').observed_upper.transform('mean')
 mse=(x-y)**2
 qp=z.assign(mse=mse).groupby('plot').mse.mean().mean()
 pr=[]
 for p,g in z.groupby('plot'):
  for i,j in itertools.combinations(range(len(g)),2):
   u,v=g.iloc[i],g.iloc[j];pr.append([(u.projected_upper-v.projected_upper)*(u.observed_upper-v.observed_upper),abs(u.projected_upper-v.projected_upper),abs(u.observed_upper-v.observed_upper)])
 pr=np.array(pr);out.append([alpha,arm,len(z),z.bat.nunique(),z['plot'].nunique(),qp,np.median(pr[:,1]),np.median(pr[:,2]),np.sum(pr[:,0]!=0),np.mean(pr[pr[:,0]!=0,0]>0) if np.any(pr[:,0]!=0) else np.nan])
pd.DataFrame(out,columns=['alpha','arm','rows','bats','plots','plot_centered_MSE','predicted_median_pair_gap','observed_median_pair_gap','n_nontied','pair_concordance']).to_csv(O/'apennines_family_resource_scores.csv',index=False)
