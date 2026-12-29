"""Post-result checks, explicitly exploratory; no primary model modification."""
from fit import *
z=add_phys(pd.read_csv(P/'macro_cases.csv'))
f=z.log_f-np.log(50.)
z['f2']=f**2;z['f3']=f**3;z['f_copy1']=z.log_f;z['f_copy2']=z.log_f
m={'direct':spec(BASE),'sound_descriptor':spec(BASE+['log_range','log_range_ratio']),
   'frequency_polynomial':spec(BASE+['f2','f3']),
   'frequency_duplicate':spec(BASE+['f_copy1','f_copy2'])}
out=[]
for lam in [.1,.5,2.]:mkpred(out,z,m,'nonlinear_check','standard',lam)
p=pd.DataFrame(out,columns=['analysis','scenario','ridge','method','split','forest','bat','genus','events','y','model','p','loss','train_forests','train_species'])
p.groupby(['ridge','method','split','forest','model']).loss.mean().reset_index().groupby(['ridge','method','split','model']).loss.mean().reset_index().to_csv(P/'nonlinear_diagnostic.csv',index=False)
# incremental held-forest losses for stages; positive means new arm improves.
p=pd.read_csv(P/'forest_scores.csv').query("analysis=='gedi_context' and scenario=='standard' and ridge==0.5")
g=[]
for split,d in p.groupby('split'):
    w=d.pivot(index='forest',columns='model',values='loss')
    for u,v in [('sound_stage','both_stages'),('flight_stage','both_stages'),('sound_stage','both_positive'),('flight_stage','both_positive')]:
        r=w[u]-w[v];g.append([split,u,v,r.mean(),int((r>0).sum()),len(r)])
pd.DataFrame(g,columns=['split','baseline','model','gain','wins','forests']).to_csv(P/'stage_incremental.csv',index=False)
# Within vs between landscape dependence. Forest-mean centered contrasts are not cross-validation features.
d=pd.read_csv(P/'gedi_cases.csv.gz').query("method=='capture'")
within=d[['D','C']]-d.groupby('forest')[['D','C']].transform('mean')
local=pd.read_csv(P/'local_physical.csv')
stats={'pooled_D_C_r':float(d.D.corr(d.C)),'forest_centered_D_C_r':float(within.D.corr(within.C)), 'D_delta_clutter_r':float(d.D.corr(d.delta_clutter)), 'C_delta_clutter_r':float(d.C.corr(d.delta_clutter)), 'local_access_openness_r':float(local.access.corr(local.openness))}
(P/'dependence.json').write_text(json.dumps(stats,indent=2)+'\n')
print(pd.read_csv(P/'nonlinear_diagnostic.csv').query("method=='capture' and ridge==0.5").to_string(index=False))
print(pd.read_csv(P/'stage_incremental.csv').to_string(index=False));print(stats)
