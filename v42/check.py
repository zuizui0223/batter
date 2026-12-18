"""Independent check of the primary analysis via marginal pair-inclusion probabilities.
Run: python check.py PATH_TO_DATA. No third-party packages required.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv, sys
from itertools import combinations
from math import radians, acos, sin, cos, log, comb, fsum, isclose
from statistics import mean

root = Path(sys.argv[1])
def read(name):
    with open(root / (name+'.csv'), encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def e(weights, k):
    # Coefficient of z^k in product_i (1 + w_i z).
    p = [1] + [0]*k
    for w in weights:
        for i in range(k, 0, -1):
            p[i] += w*p[i-1]
    return p[k]

def km(one, two):
    a, b = coords[one]
    c, d = coords[two]
    return 6371*acos(sin(a)*sin(c) + cos(a)*cos(c)*cos(b-d))

def evaluate(members, pool, weights, values):
    k = len(members)
    den = e(weights.values(), k)
    incl = {}
    for s,t in combinations(pool, 2):
        rest = [w for j,w in weights.items() if j not in (s,t)]
        incl[s,t] = weights[s]*weights[t]*e(rest, k-2)
    assert sum(incl.values()) == den*comb(k,2)
    out = []
    for trait in values:
        obs = mean(abs(trait[s]-trait[t]) for s,t in combinations(members,2))
        exp = fsum(abs(trait[s]-trait[t])*w for (s,t),w in incl.items()) / (den*comb(k,2))
        out.extend([obs, exp, obs-exp])
    return tuple(out)

coords = {r['landscape_id']: tuple(map(radians, map(float,(r['lat'],r['lon']))))
          for kind in ['archive','supplement'] for r in read('locations_'+kind)}
D = {r['sp']: log(float(r['LD3'])/float(r['LD5'])) for r in read('digits') if r['source_flag']=='ok'}
records = [r for r in read('capture') if r['use']=='True']
assert set(coords) == set(r['forest'] for r in records) and len(coords)==15
assert len(records)==238 and len(set((r['sp'],r['panel']) for r in records))==238
assert sum(int(r['U'])+int(r['L']) for r in records)==9019
state, history = {}, defaultdict(list)
for r in records:
    s,f = r['sp'],r['forest']
    u,l,ratio = map(float, (r['U'],r['L'],r['r']))
    assert ratio>0 and u+l>=5 and (s in D)==(r['digit_unflagged']=='1')
    label = ('missing_wing' if s not in D else
             'missing_diet' if not r['fruit'] or not r['plant'] else
             'F' if float(r['fruit'])>=50 else
             'A' if float(r['plant'])<=0.20 else 'other')
    assert state.setdefault(s,label)==label
    history[f,s].append(u/(u+ratio*l))
Y = {k:mean(y) for k,y in history.items()}
print('species', Counter(state.values()))
print('rows', Counter(state[r['sp']] for r in records))
by_site = defaultdict(list)
seen, candidates, pairs = set(), set(), set()
n = npairs = 0
print('forest group n_candidates n_shared eligible d_obs d_exp d_diff q_obs q_exp q_diff')
for f in sorted(coords):
    neighbours = {g for g in coords if f!=g and km(f,g)<=1500}
    for code in ['F','A']:
        site = {s for s,c in state.items() if c==code and (f,s) in Y}
        refs = {s:[q for (g,j),q in Y.items() if g in neighbours and j==s]
                for s,c in state.items() if c==code}
        w = {s:len(q) for s,q in refs.items() if q}
        pool = sorted(w)
        shared = sorted(site.intersection(pool))
        valid = 2<=len(shared)<len(pool)
        print(f,code,len(pool),len(shared),int(valid),end=' ')
        if valid:
            Q = {s:mean(refs[s]) for s in pool}
            values = evaluate(shared,pool,w,[D,Q])
            print(*[round(a,10) for a in values])
            by_site[f].append(values)
            seen.update(shared)
            candidates.update(pool)
            pairs.update(combinations(shared,2))
            n+=len(shared)
            npairs+=comb(len(shared),2)
        else: print('-')
def stats(rows):
    return tuple(map(mean,zip(*rows)))
scores = list(map(stats,by_site.values()))
print('sites strata focal_species focal_rows candidates unique_pairs pair_instances',
      len(scores),sum(map(len,by_site.values())),len(seen),n,len(candidates),len(pairs),npairs)
print('aggregate',*stats(scores))
print('forests positive d, q, both',sum(x[2]>0 for x in scores),sum(x[5]>0 for x in scores),
      sum(min(x[2],x[5])>0 for x in scores))
assert (len(scores),sum(map(len,by_site.values())),len(seen),n,len(candidates),len(pairs),npairs) == (11,14,15,55,25,44,107)
assert all(isclose(a,b,abs_tol=1e-12,rel_tol=0) for a,b in
           zip(stats(scores),[0.039834084714886,0.036323827846600,0.003510256868286,
                              0.302683926365136,0.318243659618596,-0.015559733253460]))
print('both positive', *[f for f,score in zip(by_site,scores) if min(score[2],score[5])>0])
