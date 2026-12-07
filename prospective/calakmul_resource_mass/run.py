import csv,json,math,sys
from pathlib import Path
import numpy as np
p=Path(__file__).parent
d=list(csv.DictReader((p/'table4.csv').open()))
for r in d:
    for k in ['captures','rate','mass_kg_ha','fruit_density_ha']:r[k]=float(r[k])
    r['site']=r['locality']+'_'+r['habitat']
sites=sorted({r['site'] for r in d})
assert len(d)==18 and len(sites)==6 and sum(r['captures'] for r in d)==729
assert all(len({r['season'] for r in d if r['site']==s})==3 for s in sites)
models={'baseline':[], 'mass':['mass_kg_ha'], 'density':['fruit_density_ha'], 'both':['mass_kg_ha','fruit_density_ha']}
def x(rows,keys,fe='habitat',levels=None):
    if levels is None:levels=sorted({r[fe] for r in rows})
    return np.array([[1,*[float(r['season']==v) for v in ['Rainy','Nortes']],*[float(r[fe]==v) for v in levels[1:]],*[math.log1p(r[k]) for k in keys]] for r in rows])
def fit(tr,te,keys):
    a,b=x(tr,keys,levels=['MOA','TSDF','TSHF']),x(te,keys,levels=['MOA','TSDF','TSHF'])
    y=np.array([r['rate'] for r in tr])
    beta,_,rank,_=np.linalg.lstsq(a,y,rcond=None)
    assert rank==a.shape[1],(rank,a.shape)
    return (b@beta).tolist()
def cv(group):
    result=[]
    for g in sorted({r[group] for r in d}):
        tr=[r for r in d if r[group]!=g];te=[r for r in d if r[group]==g]
        y=np.array([r['rate'] for r in te]); pred={k:fit(tr,te,keys) for k,keys in models.items()}
        result.append(dict(group=g,n=len(te),mse={k:float(np.mean((y-v)**2)) for k,v in pred.items()},predictions=[dict(site=r['site'],season=r['season'],observed=r['rate'],**{k:v[i] for k,v in pred.items()}) for i,r in enumerate(te)]))
    return dict(folds=result,mean_mse={k:float(np.mean([r['mse'][k] for r in result])) for k in models})
def within(rows,keys):
    a=x(rows,keys,fe='site');y=np.array([r['rate'] for r in rows])
    beta,_,rank,_=np.linalg.lstsq(a,y,rcond=None)
    assert rank==a.shape[1],(rank,a.shape)
    return dict(zip(keys,beta[-len(keys):].tolist()))
pooled={}
for k in ['mass_kg_ha','fruit_density_ha']:
    a=np.array([[1,r[k]] for r in d]);y=np.array([r['rate'] for r in d]);b=np.linalg.lstsq(a,y,rcond=None)[0]
    pooled[k]={'intercept':float(b[0]),'slope':float(b[1]),'r2':float(1-np.sum((y-a@b)**2)/np.sum((y-y.mean())**2))}
v=list(csv.DictReader((p/'table3_totals.csv').open()))
for r in v:
    h=[float(r[k]) for k in ['lower_lt3m','middle_3to6_5m','upper_gt6_5m']]
    r.update(total=sum(h),upper_share=h[2]/sum(h))
h=[sum(float(r[k]) for r in v) for k in ['lower_lt3m','middle_3to6_5m','upper_gt6_5m']]
a=cv('site');b=cv('locality')
res={'source':'10.1080/00222930802478651, Tables 3–4, rounded author-published summaries','n':len(d),'total_captures':sum(r['captures'] for r in d),'pooled_raw':pooled,'held_site':a,'held_locality':b,'within_site_season':{k:within(d,v) for k,v in models.items() if v},'within_joint_omit':{s:within([r for r in d if r['site']!=s],models['both']) for s in sites},'mass_wins_sites_vs_density':sum(r['mse']['mass']<r['mse']['density'] for r in a['folds']),'mass_wins_localities_vs_density':sum(r['mse']['mass']<r['mse']['density'] for r in b['folds']),'vertical':{'habitats':v,'pooled_mass':h,'pooled_upper_share':h[2]/sum(h),'equal_habitat_upper_share':float(np.mean([r['upper_share'] for r in v]))}}
print(json.dumps(res,indent=2))
