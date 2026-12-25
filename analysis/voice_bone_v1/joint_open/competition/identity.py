"""Plant species/genus overlap as documented potential diet, not local measured resource use."""
from pathlib import Path
import re
P=Path(__file__).resolve().parent
exec(compile((P/'run.py').read_text().split('samples={}')[0],str(P/'run.py'),'exec'))
OUT=Path(__file__).resolve().parent
food=read('food_links')
# Use seed-dispersal network records and NeoBat plant interactions; exact labels only.
food=food[(food.food_kind=='plant')&food.source.isin(['seed-dispersal networks (B64C)','NeoBat interactions'])&food.accepted_key.notna()].copy()
food['label']=food.food.str.lower().str.strip().str.replace('_',' ',regex=False).str.replace(r'\s+',' ',regex=True)
food=food[food.label.str.fullmatch(r'[a-z]+ [a-z][a-z-]+',na=False)&~food.label.str.contains(r'\b(?:sp|spp|cf|aff|unknown|indet|unidentified)\b',regex=True)]
food['genus']=food.label.str.split().str[0]
g=d[(d.method=='capture')&(d.fam=='Phyllostomidae')&(d.diet_fruit_pct>=70)&~d.hdc].copy()
ids=g[['accepted_key','taxon_key']].drop_duplicates()
food=food.merge(ids,on='accepted_key')
res=[];cov=[];allrows=[];profiles=[]
# Independently of observed heights, choose taxa with >=5 documented exact plant taxa.
valid=food.groupby('taxon_key').label.nunique();studies=food.groupby('taxon_key').study.nunique()
for threshold in [5,10]:
 for unit in ['label','genus']:
  use=valid[valid>=threshold].index
  f=food[food.taxon_key.isin(use)]
  sets=f.groupby('taxon_key')[unit].agg(set).to_dict()
  for sp,fs in sets.items():profiles.append([threshold,unit,sp,valid[sp],studies[sp],len(fs)])
  for rec in [5,10]:
   rows=[]
   for panel,h in g[g.taxon_key.isin(sets)&(g.records>=rec)].groupby('panel_id'):
    h=h.sort_values('taxon_key').reset_index(drop=True)
    if len(h)<3:continue
    S=h.taxon_key.tolist();K=cov_of(S);ranks=(h.q.rank()-1)/(len(h)-1)
    U=np.array([[len(sets[x]&sets[y])/len(sets[x]|sets[y]) for y in S] for x in S])
    for i,j in zip(*np.triu_indices(len(h),1)):
     other=np.ones(len(h),bool);other[[i,j]]=False
     common=np.minimum(U[i,other],U[j,other]);x,y=h.iloc[i],h.iloc[j]
     rows.append([x.landscape_id,panel,S[i],S[j],abs(x.q-y.q),abs(ranks[i]-ranks[j]),U[i,j],common.sum(),common.mean(),len(h),min(x.records,y.records),abs(x.lr-y.lr),abs(x.mass-y.mass),np.sqrt(max(0,K[i,i]+K[j,j]-2*K[i,j])),abs(np.log(valid[S[i]])-np.log(valid[S[j]]))])
   h=pd.DataFrame(rows,columns=['forest','panel','sp1','sp2','gap','rankgap','overlap','load','meanload','richness','minrecords','bone','mass','phylo','samplingdiff']).assign(pair=lambda h:h.sp1+'|'+h.sp2)
   if h.empty:continue
   label=f'plant_{unit}_min{threshold}'
   allrows.append(h.assign(sample=label,min_capture=rec))
   cov.append([label,rec,h.forest.nunique(),len(set(h.sp1)|set(h.sp2)),h.pair.nunique(),len(h),h.overlap.mean()])
   for resp in ['gap','rankgap']:
    # Sampling coverage confounding: difference in documented plant counts.
    for mdl,ctl,fe in [('panel',[],['panel']),('traits',['bone','mass','phylo','samplingdiff'],['panel']),('species_traits',['bone','mass','phylo','samplingdiff'],['panel','species'])]:
     r=fit(h,resp,'overlap',ctl,fe)
     if r:res.append([label,rec,'static',resp,mdl,'overlap',*r])
    hh=h[h.groupby('pair').forest.transform('nunique')>=2].copy()
    for x in ['load','meanload']:
     r=fit(hh,resp,x,[],['panel','pair'])
     if r:res.append([label,rec,'repeated_pair',resp,'pair_panel',x,*r])
pd.DataFrame(res,columns=['sample','minrecords','test','outcome','model','term','rows','forests','panels','pairs','species','beta','lo','hi','p_wild','x_variance','partial_r2']).to_csv(OUT/'identity_effects.csv',index=False)
pd.DataFrame(cov,columns=['sample','minrecords','forests','species','pairs','rows','mean_overlap']).to_csv(OUT/'identity_coverage.csv',index=False)
pd.DataFrame(profiles,columns=['min_links','unit','taxon_key','documented_species','studies','items']).to_csv(OUT/'identity_profiles.csv',index=False)
pd.concat(allrows).to_csv(OUT/'identity_pairs.csv.gz',index=False,compression={'method':'gzip','mtime':0})
