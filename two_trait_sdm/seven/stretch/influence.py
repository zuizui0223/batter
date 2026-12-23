from decompose import *
d=data('matched')
out=[]
for rho in [.02,.10]:
 for field in ['f','s']:
  for key in sorted(d[field].unique()):
   out.append([rho,field,key,*estimate(d[d[field]!=key],rho,'band')])
v=pd.DataFrame(out,columns='rho field omitted rows contrasts shift_sd stretch_sd species_forest_sd shift_LR stretch_LR species_forest_LR'.split())
v.to_csv('band_influence.csv',index=False)
print(v.loc[v.groupby(['rho','field']).stretch_LR.idxmin()].to_string(index=False))
print(v.query('rho==.02 and field=="f"')[['omitted','stretch_sd','stretch_LR']])
