"""Exploratory direct test of fruit/nonfruit slope difference after total-digit fits."""
from pathlib import Path
P0=Path(__file__).resolve().parent
exec(compile((P0/'total_extension.py').read_text().split('for src in datasets:')[0],str(P0/'total_extension.py'),'exec'))
# Group baseline = fruit; interaction = nonfruit minus fruit per ten-percent length.
# Mass x nonfruit permits size adjustment to differ; broad also includes guild-diet indicator.
for src in ['previous_total','union_total']:
  for lab in ['within','broad']:
    h=panel(a,src,lab)
    for term in ['t3','t5','mass']:h[term+'_nf']=h[term]*h.guild.ne('fruit').astype(float)
    h['nf']=h.guild.ne('fruit').astype(float)
    cols=['t3','t5','mass','t3_nf','t5_nf','mass_nf']+(['nf'] if lab=='broad' else [])
    for nm,cc in [('guild_interaction_size',cols),('guild_interaction_full',cols+A+W)]:
        fit(h,src,lab,nm,cc,save_rows=True)
C=pd.DataFrame(cov);E=pd.DataFrame(eff)
for nm,obj in [('coverage',C),('effects',E),('diagnostics',pd.DataFrame(diag)),('matched_rows',pd.DataFrame(rows0))]:
    obj.to_csv(O/('interaction_'+nm+'.csv'),index=False)
print('PASS',len(C),C.fit.sum(),len(E))
