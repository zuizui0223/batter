"""Exploratory follow-up of selected cutoff; not independent confirmation."""
from pathlib import Path
p=Path(__file__).resolve().parent/'run.py'
exec(compile(p.read_text().split('effects=[];cv=[];comb=[]')[0],str(p),'exec'))
rows=[]; groups=[]; regions={'Aargau':'Europe','Amana':'SouthAmerica','BDFFP':'SouthAmerica','Bavarian':'Europe','Belarus':'Europe','Limousin':'Europe','Nouragues':'SouthAmerica','Redwood_CA':'NorthAmerica','Thayatal':'Europe','Apennines':'Europe'}
for lab,g,terms in [('broad',broad,['peak','mass']),('complete',full,['peak','lr','lb','dur','mass']),('broad_no_Redwood',prep(broad[broad.landscape_id!='Redwood_CA'],['peak','mass']),['peak','mass'])]:
 g=g.assign(region=g.landscape_id.map(regions))
 assert g.region.notna().all()
 sp=g.groupby('taxon_key').agg(q=('q','mean'),freq=('peak_frequency_khz','first')).reset_index()
 for c in [35,42,43]:
  for low,h in sp.groupby(sp.freq<=c):
   groups.append([lab,c,low,len(h),h.q.mean(),(h.q>.5).mean()])
 for hold in ['landscape_id','region']:
  for f in sorted(g[hold].unique()):
   h=g[g[hold]!=f];v=g[g[hold]==f];X,V=scale(h,v,terms)
   cands=[c for c in range(20,71) if valid_cut(h,c)]
   models=[('linear',X,V),('quadratic',np.c_[X,X[:,0]**2],np.c_[V,V[:,0]**2]),('cubic',np.c_[X,X[:,0]**2,X[:,0]**3],np.c_[V,V[:,0]**2,V[:,0]**3])]
   c=np.nan
   if cands:
    c=min(cands,key=lambda c:mse_train(h,add_col(h,X,'step_linear',c))[0])
    models.append(('selected_step_linear',add_col(h,X,'step_linear',c),add_col(v,V,'step_linear',c)))
   for mode,Z,W in models:
    rows.append([lab,hold,f,mode,c if mode=='selected_step_linear' else np.nan,loss(h,Z,v,W)])
   if not cands:rows.append([lab,hold,f,'selected_step_linear',np.nan,np.nan])
pd.DataFrame(rows,columns=['sample','holdout_unit','held','model','selected_cut','mse']).to_csv(OUT/'threshold_followup.csv',index=False)
pd.DataFrame(groups,columns=['sample','cut','low','species','mean_upper_share','fraction_above_half']).to_csv(OUT/'threshold_groups.csv',index=False)
# Observed joint trait support; descriptive only.
s=full.drop_duplicates('taxon_key');med=s[['lr','peak']].median()
full['bone_high']=full.lr>med.lr;full['low_peak']=full.peak>med.peak
group=full.groupby(['taxon_key','bone_high','low_peak']).agg(q=('q','mean'),y=('y','mean')).reset_index().groupby(['bone_high','low_peak']).agg(species=('q','size'),mean_upper_share=('q','mean'),mean_centered_rank=('y','mean')).reset_index()
group.to_csv(OUT/'observed_combinations.csv',index=False)
