# reuse exact prepared data/model functions without rerunning the original results
from pathlib import Path
src=Path('analyze.py').read_text()
exec(src.split('R=[]; M=[]; D=[]; dyads=[]')[0])
rows=[]
for threshold in [5,10]:
 for method in ['capture','acoustic']:
  for name,guild,food,fcols,kind in specs+[(f'coarse_{guild}',guild,m[['bat']].copy(),[],'coarse') for guild in ['fruit','insect']]:
   g=v[(v.n>=threshold)&v.method.eq(method)&v.guild.eq(guild)].merge(food,on='bat',validate='many_to_one')
   for tier,extras in [('resource_only',fcols),('digits_resource',['DIII','DV']+fcols),('peak_resource',['peak']+fcols),('all_traits',['DIII','DV','peak']+fcols)]:
    if not extras or (kind!='coarse' and tier=='all_traits'):continue
    for adj,base in [('climate_mass',['mass']+clim),('mass_only',['mass'])]:
     # primary reduced fits: specific recorded food dataset, same within-panel guild
     meta=dict(threshold=threshold,method=method,guild=guild,food=name,tier=tier,adjust=adj)
     rows.append(fit_record(g,base,extras,meta))
     if adj=='climate_mass' and tier in ['digits_resource','peak_resource','all_traits']:
      h=prepare(g,base+extras)
      if len(h):
       dum=pd.get_dummies(h.family,prefix='fam',drop_first=True,dtype=float);h=pd.concat([h,dum],axis=1)
       rows.append(fit_record(h,base+list(dum.columns),extras,dict(meta,adjust='climate_mass_family'),False))
o=pd.DataFrame(rows);o.to_csv('outputs/tiered_models.csv',index=False)
cols=['method','food','tier','adjust','rows','species','forests','beta_DIII','beta_DV','beta_peak','beta_resource','partial_R2_digits','partial_R2_peak','partial_R2_food','condition']
print(o.query("threshold==5 and status=='exploratory' and adjust=='climate_mass'").reindex(columns=cols).to_string(index=False))
