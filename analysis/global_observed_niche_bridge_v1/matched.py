from pathlib import Path
src=Path('analyze.py').read_text();exec(src.split('R=[]; M=[]; D=[]; dyads=[]')[0])
R=[]
for threshold in [5,10]:
 for method in ['capture','acoustic']:
  for name,guild,food,fcols,kind in specs:
   g=v[(v.n>=threshold)&v.method.eq(method)&v.guild.eq(guild)].merge(food,on='bat',validate='many_to_one')
   for traits in [['DIII','DV','peak'],['DIII','DV'],['peak']]:
    for base in [['mass']+clim,['mass']]:
     h=prepare(g,base+traits+fcols)
     for incl in [False,True]:
      rec=fit_record(h,base,traits+(fcols if incl else []),dict(threshold=threshold,method=method,food=name,guild=guild,traits='+'.join(traits),climate=len(base)>1,food_included=incl))
      R.append(rec)
o=pd.DataFrame(R);o.to_csv('outputs/matched_food_adjustment.csv',index=False)
# all MDD species, exact joins; distinct method and food reference
cols=['bat','name','family','genus','realm','guild','foraging_group','climate_primary','diet_certainty','diet_fruit_pct','diet_invertebrate_pct','mass_g','digit3_mm','digit5_mm','digit_basis','peak_frequency_khz','peak_frequency_khz_basis']+[f'{c[:-5]}_{q}' for c in clim for q in ['mean','width']]
mm=m[cols].copy()
for method,g in v[v.n>=5].groupby('method'):
 x=g.groupby(['bat','landscape_id']).upper_share.mean().groupby('bat').mean().rename(method+'_forest_equal_upper_share')
 n=g.groupby('bat').agg(**{method+'_panels':('unit','nunique'),method+'_forests':('landscape_id','nunique')})
 mm=mm.merge(x,on='bat',how='left').merge(n,on='bat',how='left')
for name,guild,food,fcols,kind in specs:
 food=food.rename(columns={c:name+'_'+c for c in fcols});mm=mm.merge(food,on='bat',how='left',validate='one_to_one')
mm.to_csv('outputs/observed_three_axis_matrix.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print(o.query("threshold==5 and method=='acoustic' and food=='arthropod_order' and traits=='DIII+DV+peak' and climate").reindex(columns=['food_included','rows','species','forests','beta_DIII','beta_DV','beta_peak','partial_R2_food','condition','loo_landscape_id_DIII_same_sign','loo_landscape_id_DV_same_sign','loo_genus_DIII_same_sign','loo_genus_DV_same_sign']).to_string(index=False))
