#!/usr/bin/env python3
"""Export exact, already-public repository decision documents, never raw input tables."""
import argparse,csv,collections,hashlib,json,pathlib,re,subprocess
p=argparse.ArgumentParser()
p.add_argument('--source',required=True);p.add_argument('--census',required=True);p.add_argument('--out',required=True)
a=p.parse_args();src=pathlib.Path(a.source);census=pathlib.Path(a.census);out=pathlib.Path(a.out)
out.mkdir(parents=True,exist_ok=True);(out/'decisions').mkdir(exist_ok=True);(out/'ledgers').mkdir(exist_ok=True)
def git(*args):return subprocess.run(['git','-C',str(src),*args],capture_output=True,check=True).stdout
pat=re.compile(r'decision|verdict|判定',re.I); exts={'.md','.txt','.rst','.markdown'}
rows=list(csv.DictReader((census/'text_path_manifest.tsv').open(encoding='utf8'),delimiter='\t'))
by=collections.defaultdict(list)
for r in rows:
    pp=pathlib.PurePosixPath(r['path'])
    if pp.suffix.lower() in exts and pat.search(pp.name):by[r['blob']].append(r)
def check(data,sha):
    assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==sha
records=[]
for sha,aliases in sorted(by.items()):
    r=sorted(aliases,key=lambda x:x['path'])[0]
    data=git('cat-file','blob',sha);check(data,sha)
    assert git('rev-parse',r['representative_commit']+':'+r['path']).decode().strip()==sha
    data.decode('utf-8-sig')
    (out/'decisions'/(sha+'.md')).write_bytes(data)
    records.append({'blob':sha,'path':r['path'],'commit':r['representative_commit'],'aliases':[x['path'] for x in aliases],'bytes':len(data)})
assert len(records)==665,len(records)
ref='8ccbf4b6ac8fb37754ed25d44d9cb9393e529adc'
git('fetch','--no-tags','--depth=1','origin',ref)
prefix='manuscripts/forest_structure_resources/'
tree=git('ls-tree','-r','--name-only',ref,prefix).decode().splitlines()
names=[x for x in tree if x.startswith(prefix) and ('LEDGER' in pathlib.PurePosixPath(x).name or 'HISTORICAL_COVERAGE_v0.9.8.csv' in x or 'CURRENT_EVIDENCE_CROSSWALK_v1.0.8.md' in x or 'HISTORICAL_COVERAGE_AUDIT_v0.9.8.md' in x) and x.endswith(('.csv','.md'))]
ledger_records=[]
for path in names:
    sha=git('rev-parse',ref+':'+path).decode().strip()
    data=git('cat-file','blob',sha);check(data,sha)
    # Published derived evidence ledgers and crosswalk only, not underlying raw observations.
    name=path.replace('/','__');(out/'ledgers'/name).write_bytes(data)
    ledger_records.append({'path':path,'blob':sha,'commit':ref,'bytes':len(data)})
(out/'manifest.json').write_text(json.dumps({'decisions':records,'ledgers':ledger_records},ensure_ascii=False,indent=2))
print(json.dumps({'decision_documents':len(records),'decision_bytes':sum(r['bytes'] for r in records),'ledger_files':len(ledger_records),'ledger_paths':[x['path'] for x in ledger_records],'all_blob_and_path_hash_checks':'PASS'},indent=2))
