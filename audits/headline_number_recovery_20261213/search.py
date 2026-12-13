#!/usr/bin/env python3
"""Search exact frozen public result/summary files for two unresolved headline numbers.
Matching is retrieval only. No automatic biological interpretation."""
import argparse,csv,collections,hashlib,json,pathlib,re,subprocess
p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--census',required=True);p.add_argument('--out',required=True);a=p.parse_args()
src=pathlib.Path(a.source); out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
rows=list(csv.DictReader(open(pathlib.Path(a.census)/'text_path_manifest.tsv',encoding='utf8'),delimiter='\t'))
paths=collections.defaultdict(list)
for r in rows:paths[r['blob']].append(r)
def git(*args):return subprocess.run(['git','-C',str(src),*args],capture_output=True,check=True).stdout
# Retain all text paths from census, but avoid scanning huge raw data and code for incidental measurements.
named=re.compile(r'result|decision|summary|evidence|ledger|report|replay|readback|manuscript|analysis|diagnostic|score|metric|model|validation|fit|transfer|rank|phylog|sdm|layer|positive|README|成果|結果|判定',re.I)
exts={'.md','.markdown','.rst','.txt','.json','.csv','.tsv'}
selected=sorted(s for s,rr in paths.items() if any(pathlib.PurePosixPath(r['path']).suffix.lower() in exts and (pathlib.PurePosixPath(r['path']).suffix.lower() in {'.md','.markdown','.rst','.txt'} or named.search(r['path'])) for r in rr))
# Numbers rounding to 96.6% or 0.86 at the displayed precision.
p966=re.compile(r'(?<![\w.])(?:96\.6\d*|0\.96[56]\d*)(?![\w.])')
p86=re.compile(r'(?<![\w.])(?:0\.8[56]\d*|\.8[56]\d*|8[56]\.\d*|86)(?![\w.])')
num=re.compile(r'(?:\d*\.\d+|\d+)')
auc=re.compile(r'\bauc\b|auroc|roc[_ -]?auc|area under the roc',re.I)
gkeys=re.compile(r'genus|genera|generic|taxonom|phylog|lineage|clade|属|系統|層',re.I)
def r966(v):
    try:
      x=float(v.strip('%'))
      return 96.55<=x<96.65 or .9655<=x<.9665
    except: return False
def r86(v):
    try:
      x=float(v.strip('%'))
      return .855<=x<.865 or 85.5<=x<86.5
    except:return False
def jswalk(obj,prefix=()):
    if isinstance(obj,dict):
        for k,v in obj.items():yield from jswalk(v,prefix+(str(k),))
    elif isinstance(obj,list):
        for i,v in enumerate(obj):yield from jswalk(v,prefix+(str(i),))
    elif isinstance(obj,(int,float)) and not isinstance(obj,bool):
        yield prefix,str(obj)
def line_matches(c,typ):
    lines=c.splitlines();pat=p966 if typ=='genus_96_6' else p86;valid=r966 if typ=='genus_96_6' else r86;key=gkeys if typ=='genus_96_6' else auc
    for i,line in enumerate(lines):
        if not pat.search(line):continue
        # Markdown table headers and CSV headers frequently carry the metric name.
        ctx=' '.join(lines[max(0,i-3):i+2])
        if i>0 and (line.startswith('|') or ',' in line or '\t' in line):ctx+=' '+lines[0]+' '+' '.join(l for l in lines[max(0,i-30):i] if l.startswith('|') and key.search(l))
        if key.search(ctx) and any(valid(x.group()) for x in pat.finditer(line)):
            yield str(i+1),line[:1200],ctx[:1600]
matches=[];counts=collections.Counter()
for sha in selected:
    raw=git('cat-file','blob',sha)
    if len(raw)>4*1024*1024:counts['size_limit']+=1;continue
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha
    try:c=raw.decode('utf-8-sig')
    except UnicodeDecodeError:counts['decode_error']+=1;continue
    counts['read']+=1
    rr=sorted(paths[sha],key=lambda r:(not bool(named.search(r['path'])),r['path']));r=rr[0]
    found=[]
    for typ in ('genus_96_6','auc_0_86'):
        if c.lstrip().startswith(('{','[')):
            try:
                obj=json.loads(c)
                for pp,v in jswalk(obj):
                    k='.'.join(pp); valid=r966 if typ=='genus_96_6' else r86; key=gkeys if typ=='genus_96_6' else auc
                    if key.search(k) and valid(v):found.append((typ,k,v,'JSON field; context must be inspected'))
            except (ValueError,RecursionError):pass
        for l,v,ctx in line_matches(c,typ):found.append((typ,'line '+l,v,ctx))
    # Deduplicate per exact blob and matching endpoint; preserve all qualifying result hits, not all raw source rows.
    for typ,loc,v,ctx in sorted(set(found)):
        matches.append(dict(kind=typ,blob=sha,path=r['path'],commit=r['representative_commit'],location=loc,match=v,context=ctx))
with (out/'headline_candidates.tsv').open('w',encoding='utf8',newline='') as f:
    fields=['kind','blob','path','commit','location','match','context'];w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(matches)
summary=dict(selected_blobs=len(selected),read_status=dict(counts),matches_by_kind=dict(collections.Counter(r['kind'] for r in matches)),unique_match_blobs_by_kind={k:len({r['blob'] for r in matches if r['kind']==k}) for k in ('genus_96_6','auc_0_86')},scope='Frozen branch tips, result/summary candidate files <=4 MiB, not historical deleted commits, external draft, or all workflow artifacts. Hits are retrieval candidates, not verification.')
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
