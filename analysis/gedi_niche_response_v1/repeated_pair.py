"""Repeated dyad sensitivity, reuse frozen main estimators without executing grid."""
from pathlib import Path
P=Path(__file__).resolve().parent
exec(compile((P/'run.py').read_text().split('cov=[];co=[];vv=[];design=[];results=[]')[0],str(P/'run.py'),'exec'))
z=pairframe(prep(a,'capture','primary',4));z=z[z.groupby('key').forest.transform('nunique')>=2]
out=[]
for env in E+['upper25']:
 terms=[c+':'+env for c in ['peak','band','finger']]
 for c,b,lo,hi,sf,ss in jk(z,terms,'spacing','two_way',True):
  out.append([env,c,len(z),z.forest.nunique(),z.key.nunique(),len(set(z.a)|set(z.b)),b,lo,hi,sf,ss])
pd.DataFrame(out,columns=['environment','term','rows','forests','unique_pairs','species','beta','lo','hi','se_forest','se_species']).to_csv(O/'repeated_pair_effects.csv',index=False)
