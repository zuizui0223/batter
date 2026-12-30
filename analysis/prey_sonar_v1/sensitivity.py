import numpy as np,pandas as pd
from scipy.stats import t as student
tr=np.load('../environmental_ou_v1/trees.npz')
s=pd.read_csv('species.csv',index_col=0)
exec('def fit'+open('global.py').read().split('def fit')[1].split('return out')[0]+'return out')
s['genus']=s.index.str.split('_').str[0]
out=[]
for name,z in [('coverage',s[s.stems_coverage>=.9]),('congeners',s[s.groupby('genus').genus.transform('size')>1].copy()),('within_genus',s[s.groupby('genus').genus.transform('size')>1].copy()),('insect_direct',s[(s.diet_invertebrate_pct>=90)&s.diet_primary&(s.direct==1)])]:
 if name=='within_genus':z['family']=z.genus
 out.extend(fit(z,name,'voice_low','main',None))
f=pd.DataFrame(out,columns='mode panel response n tree model term b se p gain lambda'.split())
a=f.groupby(['panel','response','n','model','term'],sort=False).agg(b=('b','median'),lo=('b','min'),hi=('b','max'),p=('p','median'),gain=('gain','median')).reset_index()
a.to_csv('sensitivity.csv',index=False)
print(a.query('model=="stems" or (model=="rain stems" and term=="stems")').to_string(index=False))
