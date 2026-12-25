"""After posthoc.py: the 20 Apennine plots share 11 stand descriptions. Shuffle whole stands instead of plots."""
import json
src=open('run.py').read().split('a,b=h3A(),h3B()')[0]; exec(src)
st=pd.read_csv('inputs/stands.csv').set_index('plot').stand; ids=st[AP.index]; U=pd.unique(ids); m=AP['open'].groupby(ids).mean()[U]; ix=pd.Index(U).get_indexer(ids); dev=AP['open'].values-m.values[ix]
d=AB[AB.k.map(trA.lb).notna()]; d=d[d.groupby('k').ground.transform('sum')+d.groupby('k').canopy.transform('sum')>=5]; s=pd.factorize(d.k)[0]; pl=pd.Index(AP.index).get_indexer(d['plot']); sv=z(trA.lb[pd.unique(d.k)].values)[s]; f=lambda o:fit(d.canopy.values.astype(float),d.ground.values.astype(float),pl,s,sv*z(o)[pl],np.zeros(len(d)))
r={}
for nm,mk in(('stand means',lambda v:v[ix]),('stand means, plot deviations kept',lambda v:v[ix]+dev)):
    ob=f(mk(m.values)); nu=np.array([f(mk(rng.permutation(m.values))) for _ in range(4999)]); r[nm]=dict(stands=len(U),gamma=ob,p_less=(1+(nu<=ob+1e-12).sum())/5000)
c=pd.Series(sorted(AP['open'])).describe(); print(json.dumps(r,indent=1,default=float)); print(pd.DataFrame(dict(stand=ids,open=AP['open'])).groupby('stand').open.agg(['size','mean']).round(1).T.to_string()); json.dump(r,open('results/posthoc_stands.json','w'),indent=1,default=float)
