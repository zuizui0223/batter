"""Post-fit directional syndrome-axis diagnostic; reuses PR134 phylo GLS. Not confirmatory."""
from pathlib import Path
s=Path(__file__).resolve().parent.parent/'within_guild_phylo_niche_v1/run.py'
# Reuse frozen inputs, alias handling, exact covariance/SE and fit gate.
exec(compile(s.read_text().split("for (lab,m),h0 in sets.items():")[0],str(s),'exec'))
PC=['PC1','PC2','PC3'];P=pd.read_csv(O/'trait_space.csv').set_index('accepted_key')
cov=[];effects=[]
for m in ['capture','acoustic']:
 h=a[a.method==m].join(P[PC],on='key')
 for g in ['pooled','fruit','aerial']:
  q=h if g=='pooled' else h[h.guild==g]
  for scope in ['family','genus']:
   z=q.assign(block=q.block+'|'+q[scope])
   # PC1-only on same all-PC + mass complete-case cohort.
   z=z.dropna(subset=PC+['mass'])
   for name,terms in [('directional_joint',PC+['mass']),('directional_PC1',['PC1','mass'])]:
    analyze(z,'binary_'+scope,m,g,'center',name,terms,'full',False)
pd.DataFrame(cov).to_csv(O/'directional_coverage.csv',index=False)
pd.DataFrame(effects).to_csv(O/'directional_effects.csv',index=False)
