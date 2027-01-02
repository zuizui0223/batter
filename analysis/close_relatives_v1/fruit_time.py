"""python3 fruit_time.py > results/fruit_time.txt : hours of capture of New World fruit bats - Rio Itaya (repository table) and the published overlaps of Cano & Murillo-Garcia 2021 (doi:10.15517/rbt.v69i4.47487)"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); rng=np.random.default_rng(81); G=lambda k:k.split('_')[0].split(' ')[0]
c=pd.read_csv('inputs/cano2021_overlap.csv'); c['same']=c.a.map(G)==c.b.map(G); print('published overlaps: same genus %.3f (n %d), other genus %.3f (n %d)'%(c[c.same].overlap.mean(),c.same.sum(),c[~c.same].overlap.mean(),(~c.same).sum())); print(c.groupby(['site','same']).overlap.agg(['mean','size']).round(3).to_string())
d=c.overlap-c.groupby('site').overlap.transform('mean'); o=d[c.same].mean(); Z=[]
for _ in range(9999):
    s=c.same.copy()
    for k,q in c.groupby('site'):
        sp=sorted(set(q.a)|set(q.b)); m=dict(zip(sp,rng.permutation([G(x) for x in sp]))); s.loc[q.index]=q.a.map(m)==q.b.map(m)
    Z.append(d[s].mean())
Z=np.array(Z); print('same genus against the site mean %+.3f, P %.3f'%(o,(1+(np.abs(Z-Z.mean())>=abs(o-Z.mean())-1e-12).sum())/10000))
t=pd.read_csv('inputs/itaya_table2.csv').set_index('species')[['night_18_20','night_20_22','night_22_24']]; t.index=t.index.str.replace('Vampiressa','Vampyressa'); t=t[t.sum(axis=1)>=8]; p=t.div(t.sum(axis=1),axis=0); R=[(a,b,G(a)==G(b),np.minimum(p.loc[a],p.loc[b]).sum()) for i,a in enumerate(p.index) for b in p.index[i+1:]]; R=pd.DataFrame(R,columns='a b same o'.split()); print('\nRio Itaya, 8+ captures, %d species, three 2-hour blocks: same genus %.3f (n %d), other genus %.3f (n %d)'%(len(p),R[R.same].o.mean(),R.same.sum(),R[~R.same].o.mean(),(~R.same).sum())); print(R[R.same].round(2).to_string(index=False))
