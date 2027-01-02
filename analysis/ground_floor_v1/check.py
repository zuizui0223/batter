"""python3 check.py > results/check.txt : after the result. Leave-one-out, continents, lowest species."""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); D=pd.read_csv('results/rows.csv'); p=D[D.plant&(D.n>=3)]
a=p.groupby(['world','forest']).up.agg(low=lambda v:(v<.5).mean(),mean='mean',k='size').reset_index(); a=a[a.k>=3]; d=lambda a,m:a[a.world=='Old'][m].mean()-a[a.world=='New'][m].mean()
z=[(f,d(a[a.forest!=f],'low'),d(a[a.forest!=f],'mean')) for f in a.forest]; print('leave one forest out: low-floor share difference %.2f..%.2f, mean height difference %.2f..%.2f'%(min(x[1] for x in z),max(x[1] for x in z),min(x[2] for x in z),max(x[2] for x in z)))
a['part']=np.where(a.world=='New','New',np.where(a.forest.isin(['Tai','Afi','Simandou','Mulanje']),'Africa','Asia')); print(a.groupby('part')[['low','mean']].agg(['mean','size']).round(2).to_string())
rng=np.random.default_rng(4)
for c in('Africa','Asia'):
    b=a[a.part.isin([c,'New'])]; w=(b.part==c).values; v=b['mean'].values; l=b.low.values; o=(v[w].mean()-v[~w].mean(),l[w].mean()-l[~w].mean()); y=np.array([(lambda s:(v[s].mean()-v[~s].mean(),l[s].mean()-l[~s].mean()))(rng.permutation(w)) for _ in range(9999)]); print(c,'against New World: mean %+.2f P %.4f; low-floor share %+.2f P %.4f'%(o[0],(1+(abs(y[:,0])>=abs(o[0])-1e-12).sum())/1e4,o[1],(1+(abs(y[:,1])>=abs(o[1])-1e-12).sum())/1e4))
m=p.groupby(['world','key']).up.mean()
for c in(.25,.33,.4,.5): print('species under %.2f:'%c,{w:f'{(m[w]<c).sum()}/{len(m[w])}' for w in('New','Old')})
print('lowest New World species:',m['New'].sort_values().head(12).round(2).to_dict())
h=D[(D.n>=3)&D.echo&(D.world=='Old')]; print('echolocating bats in Old World nets, all forests: %d records %d species, mean upper share %.2f; fruit bats %.2f'%(len(h),h.key.nunique(),h.groupby('forest').up.mean().mean(),a[a.world=='Old']['mean'].mean()))
# pooled captures, every Old World forest: how many captures in the lower nets per unit effort are not needed here; see rows.csv
