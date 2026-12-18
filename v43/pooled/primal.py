"""Independent primal-ridge reconstruction of the main forest holdout and ranks.

Run in pooled/ with python3 primal.py, or pass that folder as the first argument.
An optional second argument points to the main forest predictions for a row check.
"""
import csv
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean
import sys
import numpy as np

base = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
data = base.parents[1]/'v42'/'data'

def read(p):
    with p.open(newline='', encoding='utf-8') as fh:
        return list(csv.DictReader(fh))

def genus(sp):
    return sp.split('_',1)[0]

links = {'artibeus_watsoni':'dermanura_watsoni'}
for r in read(base/'links.csv'):
    for key in ('source','key'):
        links[r[key]] = r['accepted']

included = {r['panel'] for r in read(data/'capture.csv') if r['use']=='True'}
raw = [r for r in read(data/'pair_decisions_v09.csv')
       if r['panel_id'] in included and r['method']=='capture'
       and r['paired_counts_known']==r['binomial_archive_key']==r['effort_ratio_consistent']=='1'
       and r['absolute_effort_ratio_conflict']=='0' and float(r['effort_ratio'])>0
       and float(r['count_total'])>=1]
assert len(included)==17 and len(raw)==415
bad = {r['taxon_key'] for r in raw if r['historical_name_collision']=='1'}
taxa = defaultdict(set)
response = defaultdict(lambda:defaultdict(dict))
for r in raw:
    raw_key=r['taxon_key']
    name=links.get(raw_key,raw_key)
    f,p=r['landscape_id'],r['panel_id']
    n,u,l,eff=[float(r[k]) for k in ('count_total','upper_count','lower_count','effort_ratio')]
    assert n==u+l
    if raw_key not in bad:
        taxa[p].add(name)
    if n>=5:
        assert p not in response[name][f]
        response[name][f][p]=100*u/(u+eff*l)

out={}
observed=defaultdict(dict)
for name, records in sorted(response.items()):
    if len(records)<3:
        continue
    sites=sorted(records)
    co={p: {k for k in taxa[p] if k!=name and genus(k)==genus(name)} for f in sites for p in records[f]}
    for f in sites:
        for p,y in records[f].items():
            observed[f,p][name]=y
        train=[t for t in sites if t!=f]
        # Only names already encountered in training can inform a nonzero slope.
        labels=sorted(set().union(*(co[p] for t in train for p in records[t])))
        def features(t):
            return [mean(int(k in co[p]) for p in records[t]) for k in labels]
        X=np.array([features(t) for t in train],float)
        target=np.array(features(f),float)
        y=np.array([mean(records[t].values()) for t in train])
        xc=X-X.mean(axis=0)
        beta=np.linalg.solve(xc.T@xc+2*np.eye(len(labels)),xc.T@(y-y.mean()))
        estimate=np.clip(y.mean()+(target-X.mean(axis=0))@beta,0,100)
        out[name,f]=dict(observed=mean(records[f].values()),base=y.mean(),pred=estimate,
                         train='|'.join(train),partners='|'.join(sorted(set.union(*(co[p] for p in records[f])))),
                         varying_names='|'.join(k for k,col in zip(labels,X.T) if min(col)!=max(col)))

assert len(out)==148 and len({s for s,_ in out})==28
assert sum(bool(r['varying_names']) for r in out.values())==119
assert sum(bool(r['partners']) for r in out.values())==86
errors=defaultdict(list)
for (s,f),r in out.items():
    errors[f].append([abs(r[k]-r['observed']) for k in ('base','pred')])
loss=np.array([np.mean(v,axis=0) for v in errors.values()])
assert loss.shape==(15,2) and (loss[:,1]<loss[:,0]).sum()==5
np.testing.assert_allclose(loss.mean(axis=0),[20.49961922330623,21.10959335040226],rtol=0,atol=1e-8)
print('Forest-balanced MAE:',loss.mean(axis=0))

def sign(z):
    return 0 if abs(z)<=1e-9 else (1 if z>0 else -1)

for label,count,expected in [('all',1007,[73.5188235397,71.3731408962]),('congeneric',60,[75.5494505495,75.5036630037]),('other',947,[72.8154346932,69.6833302197])]:
    scores=defaultdict(list)
    n=0
    for (f,p),panel in observed.items():
        correct=[]
        for a,b in combinations(panel,2):
            if label!='all' and (label=='congeneric')!=(genus(a)==genus(b)):
                continue
            actual=sign(panel[a]-panel[b])
            if actual:
                correct.append([50*(1+actual*sign(out[a,f][k]-out[b,f][k])) for k in ('base','pred')])
        if correct:
            n+=len(correct)
            scores[f].append(np.mean(correct,axis=0))
    balanced=np.mean([np.mean(p,axis=0) for p in scores.values()],axis=0)
    assert n==count
    np.testing.assert_allclose(balanced,expected,rtol=0,atol=1e-8)
    print(label,'non-tied pair observations:',n,'accuracy:',balanced)

if len(sys.argv)>2:
    reference=read(Path(sys.argv[2]))
    assert len(reference)==len(out)
    for r in reference:
        values=out.pop((r['species'],r['forest']))
        for k in ('train','partners','varying_names'):
            assert r[k]==values[k],(k,r[k],values[k])
        for k in ('base','pred','observed'):
            assert abs(float(r[k])-values[k])<1e-8
    assert not out
    print('PASS: all 148 predictions, training forests and focal partner lists')
