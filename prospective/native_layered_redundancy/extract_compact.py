"""Rebuild the compact regional plant masks from the pinned B58F ZIP and exact parent_metrics.csv.
Usage: python extract_compact.py b58f.zip parent_metrics.csv input.b64
"""
import csv, json, hashlib, zipfile, sys, io, gzip, base64
from pathlib import Path
p, pm, out = map(Path, sys.argv[1:4])
raw=p.read_bytes()
assert hashlib.sha256(raw).hexdigest()=='467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e'
b=pm.read_bytes()
assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe'
ids=sorted(int(r['parent']) for r in csv.DictReader(io.StringIO(b.decode())))
assert len(ids)==len(set(ids))==491
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    assert z.testzip() is None
    def read(name): return list(csv.DictReader(io.TextIOWrapper(z.open(name),encoding='utf-8-sig')))
    ledger=read('resource_source_ledger.csv')
    parents=read('parent_botanical_area.csv')
    native=read('plant_native_areas.csv')
    current=read('plant_current_areas.csv')
sp='artibeus_concolor artibeus_lituratus artibeus_obscurus artibeus_planirostris carollia_brevicauda carollia_perspicillata chiroderma_villosum choeroniscus_minor glossophaga_soricina lonchophylla_thomasi phylloderma_stenops rhinophylla_pumilio sturnira_tildae uroderma_bilobatum'.split()
native_map={}; current_map={}
for data,mp in [(native,native_map),(current,current_map)]:
    for r in data: mp.setdefault(r['accepted_id'],set()).add(r['area'])
assert all(k in current_map and v<=current_map[k] for k,v in native_map.items())
par={int(r['parent_id']):r['area'] for r in parents if r['area_status']=='UNIQUE'}
areas=sorted({par[i] for i in ids if i in par})
ai={a:j for j,a in enumerate(areas)}
species={}; plantids=set()
for s in sp:
    d=[r for r in ledger if r['bat']==s.replace('_',' ') and r['Interaction']=='Frugivory']
    f={}; orig=set(); matched=set()
    for r in d:
        orig.add(r['plant']); i=r['accepted_id']
        if r['status']=='matched' and r['has_native_area']=='True' and i in native_map:
            matched.add(r['plant']); f.setdefault(i,set()).add(r['RefCode']); plantids.add(i)
    species[s]={'original':len(orig),'matched':len(matched),'foods':{i:len(v) for i,v in sorted(f.items())}}
plantids=sorted(plantids); pl={i:k for k,i in enumerate(plantids)}
plinfo=[[i,sum(1<<ai[a] for a in native_map[i] if a in ai),sum(1<<ai[a] for a in current_map[i] if a in ai)] for i in plantids]
ss=[[k,v['original'],v['matched'],[[pl[i],n] for i,n in v['foods'].items()]] for k,v in sorted(species.items())]
data={'parents':[[i,ai[par[i]] if i in par else -1] for i in ids],'areas':areas,'plants':plinfo,'species':ss}
s=json.dumps(data,separators=(',',':'),sort_keys=True).encode()
assert hashlib.sha256(s).hexdigest()=='22f9d5a1b53bb8338198421a2f6d1b5071759f2a649c75e411ba467a57350541'
with out.open('x') as f: f.write(base64.b64encode(gzip.compress(s,mtime=0)).decode()+'\n')
