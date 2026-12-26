"""python3 check.py : the main A and B values again without the shared code"""
import csv,gzip,math,io,itertools; from collections import defaultdict; from scipy.stats import rankdata; import numpy as np
S=list(csv.DictReader(open('../complete_v1/inputs/surveys.csv'))); K={r['taxon_key']:r['accepted_key'] for r in csv.DictReader(open('../new_sources_v1/inputs/keys.csv'))}
def A(sel,col):
    v={};F=defaultdict(set)
    for r in S:
        if r['landscape_id']!='Greensboro' and sel(r) and r[col] and not(col=='bone' and float(r['bone_level'])>3): k=K.get(r['taxon_key'],r['taxon_key']); v.setdefault(k,float(r[col])); F[r['landscape_id']].add(k)
    o=[np.mean([min(abs(v[a]-v[b]) for b in f if b!=a) for a in f]) for f in F.values() if len(f)>=5]; return len(o),np.mean(o)
print('A fruit bone',A(lambda r:r['family']=='Phyllostomidae' and r['guild']=='fruit' and r['method']=='capture','bone')); print('A insect voice',A(lambda r:r['family']!='Phyllostomidae' and r['high_duty']!='True' and not r['taxon_key'].startswith('pteronotus_p') and float(r['invertebrate_diet'] or 100)>=90,'peak'))
T=defaultdict(set)
for r in S:
    if r['family']=='Pteropodidae': T[r['landscape_id']].add((r['taxon_key'],bool(r['bone'])))
print('fruit bats of the Old World per forest (species, with bone)',{k:(len(v),sum(b for _,b in v)) for k,v in T.items()})
