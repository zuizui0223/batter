from ratio import d,t2,primary
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from itertools import combinations
out=Path(__file__).resolve().parent
ratio=np.log(t2.LD3/t2.LD5)
results=[]
for name,dd in [('full',d),('n10',d[d.min_n>=10]),('vouchers2',d[d.vouchers>=2]),('noMadre',d[d.forest!='Madre_Selva'])]:
    # Same panel only. Average sign agreement across panel combinations for each forest pair.
    vals=[]
    for (a,b),e in dd.groupby(['a','b']):
        h=e.groupby('forest').hit.mean()
        if len(h)<3:continue
        agree=np.mean([x*y+(1-x)*(1-y) for x,y in combinations(h,2)])
        vals.append([a,b,abs(ratio[a]-ratio[b]),len(h),agree,h.mean(),e.old_pair.iloc[0]])
    r=pd.DataFrame(vals,columns=['a','b','dist','forests','agreement','accuracy','old'])
    if name=='full':r.to_csv(out/'expanded_pairs.csv',index=False)
    cut=pd.read_csv(out/'ratio_association.csv').median_loggap.iloc[0]
    for subset,g in [('all',r),('additional',r[~r.old])]:
        if not len(g):continue
        near=g[g.dist<=cut];far=g[g.dist>cut]
        results.append([name,subset,len(g),g.accuracy.mean(),spearmanr(g.dist,g.agreement).statistic if len(g)>2 else np.nan,len(near),near.agreement.mean(),len(far),far.agreement.mean()])
tab=pd.DataFrame(results,columns='case subset pairs accuracy rho near_n near_agreement far_n far_agreement'.split())
tab.to_csv(out/'extended_stability.csv',index=False)
print(tab.round(3).to_string(index=False))
# Supplementary composition checks; missing diet metadata excluded per subset.
from fit import a as raw,diet
U=raw[raw.diet_complete==1].groupby('taxon_key')[diet].first()/100
family=pd.read_csv(out.parent/'prospective/trait_divergence_depth/outputs/diet_species.csv').set_index('species').family
over=np.minimum(U.reindex(d.a).values,U.reindex(d.b).values).sum(axis=1)
same=(d.a.map(family)==d.b.map(family))&d.a.map(family).notna()
congen=d.a.str.split('_').str[0]==d.b.str.split('_').str[0]
extra=[]
for key,mask in [('same_genus',congen),('same_family_known',same),('diet70',over>=.7-1e-10),('diet100',over>=1-1e-10),('diet70_other_pairs',(over>=.7-1e-10)&~d.old_pair)]:
    g=d[mask]
    s=g.groupby(['forest','panel']).hit.mean().groupby(level=0).mean()
    dy=g.groupby(['a','b','forest']).hit.mean().groupby(level=[0,1]).mean()
    extra.append([key,len(s),len(dy),len(g),s.mean(),dy.mean(),g.hit.mean()])
data=pd.DataFrame(extra,columns='subset forests dyads n equal_forest equal_dyad pooled'.split())
print(data.round(3).to_string(index=False))
data.to_csv(out/'composition.csv',index=False)
