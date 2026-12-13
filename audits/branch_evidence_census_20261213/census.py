#!/usr/bin/env python3
"""Read-only, pinned tip census; lexical triage is NOT evidence adjudication."""
import argparse,csv,collections,json,re,subprocess,pathlib,hashlib
p=argparse.ArgumentParser()
p.add_argument('--snapshot',required=True)
p.add_argument('--source',required=True)
p.add_argument('--out',required=True)
a=p.parse_args()
src=pathlib.Path(a.source).resolve()
out=pathlib.Path(a.out).resolve();out.mkdir(parents=True,exist_ok=True)
snapshot=pathlib.Path(a.snapshot).read_bytes()
rows=list(csv.DictReader(snapshot.decode().splitlines(),delimiter='\t'))
heads=collections.defaultdict(list)
for r in rows: heads[r['commit']].append(r['branch'])
def git(*args,check=True):
    return subprocess.run(['git','-C',str(src),*args],capture_output=True,check=check)
if not src.exists():
    src.mkdir(parents=True)
    git('init','-q')
    git('remote','add','origin','https://github.com/zuizui0223/batter.git')
    # Only data retrieval, never check out or execute historical branch code.
    git('fetch','--no-tags','--depth=1','--no-recurse-submodules','origin','+refs/heads/*:refs/remotes/origin/*')
missing=[s for s in heads if git('cat-file','-e',s+'^{commit}',check=False).returncode]
for i in range(0,len(missing),20):
    git('fetch','--no-tags','--depth=1','--no-recurse-submodules','origin',*missing[i:i+20])
exts={'.md','.markdown','.rst','.txt','.json','.csv','.tsv','.yml','.yaml'}
bodyexts={'.md','.markdown','.rst','.txt'}
named=re.compile(r'decision|verdict|conclusion|findings?|results?|evidence|summary|audit|readback|判定|結果|成果',re.I)
signals=re.compile(r'\b(?:pass(?:ed)?|positive|support(?:ed)?|improv(?:e|ed|ement)|reproduc(?:ed|ible)|retain(?:ed)?|fail(?:ed|ure)?|unsupported|not supported|stop|blocked|unresolved|negative|null|no evidence|conditional|descriptive)\b|支持|肯定|改善|再現|未支持|否定|不合格|未成立|保留|中止|停止|条件付き',re.I)
verdict=re.compile(r'^\s*(?:#{1,6}\s*)?(?:\*{0,2})(?:decision|verdict|status|判定|結論)\b',re.I)
pathheads=collections.defaultdict(set)
paths=collections.defaultdict(set)
tree_entries=0
for s in sorted(heads):
    raw=git('ls-tree','-r','-z','--full-tree',s).stdout
    for rec in raw.split(b'\0'):
        if not rec: continue
        tree_entries+=1
        meta,path=rec.split(b'\t',1)
        mode,kind,sha=meta.decode().split()
        if kind!='blob': continue
        path=path.decode('utf-8','replace')
        ext=pathlib.PurePosixPath(path).suffix.lower()
        if ext not in exts: continue
        pathheads[(path,sha)].add(s);paths[sha].add(path)
def tsv(name,fields,rows):
    with (out/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',extrasaction='ignore')
        w.writeheader();w.writerows(rows)
tsv('text_path_manifest.tsv',['path','blob','representative_commit','unique_tip_count'],(
    dict(path=path,blob=sha,representative_commit=sorted(ss)[0],unique_tip_count=len(ss))
    for (path,sha),ss in sorted(pathheads.items())))
# All distinct markdown/text blobs are examined; structured result/decision/ledger
# files are examined only if named as candidates. Every other text path stays
# discoverable in the complete manifest. Size/decoding errors remain visible.
selected=sorted(s for s,pp in paths.items() if any(pathlib.PurePosixPath(x).suffix.lower() in bodyexts or named.search(pathlib.PurePosixPath(x).name) for x in pp))
check=subprocess.run(['git','-C',str(src),'cat-file','--batch-check=%(objectname) %(objecttype) %(objectsize)'],input=('\n'.join(selected)+'\n').encode(),capture_output=True,check=True)
sizes={}
for line in check.stdout.decode().splitlines():
    bits=line.split()
    if len(bits)==3 and bits[1]=='blob': sizes[bits[0]]=int(bits[2])
proc=subprocess.Popen(['git','-C',str(src),'cat-file','--batch'],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
records=[]; counts=collections.Counter()
for s in selected:
    pp=sorted(paths[s]); representative=pp[0]; status='READ';title='';verdict_labels=[];hits=[]
    if s not in sizes: status='MISSING_OBJECT'
    elif sizes[s]>4*1024*1024: status='SIZE_LIMIT'
    else:
        proc.stdin.write((s+'\n').encode());proc.stdin.flush()
        hdr=proc.stdout.readline().decode().split()
        if len(hdr)!=3 or hdr[0]!=s or hdr[1]!='blob': raise RuntimeError('unexpected cat-file response '+str(hdr))
        n=int(hdr[2]);data=proc.stdout.read(n)
        if proc.stdout.read(1)!=b'\n' or len(data)!=n: raise RuntimeError('incomplete object '+s)
        if hashlib.sha1(b'blob '+str(n).encode()+b'\0'+data).hexdigest()!=s: raise RuntimeError('blob hash mismatch '+s)
        try: content=data.decode('utf-8-sig')
        except UnicodeDecodeError: status='DECODE_ERROR';content=''
        if status=='READ':
            lines=content.splitlines()
            # Titles only for Markdown/text, never raw data rows.
            if any(pathlib.PurePosixPath(x).suffix.lower() in bodyexts for x in pp):
                title=next((x.lstrip('# ').strip()[:200] for x in lines[:30] if x.startswith('# ')),'')
                for line in lines:
                    if verdict.match(line):
                        # Record the presence of a decision line and normalized lexical labels,
                        # not the line itself or raw third-party source data.
                        verdict_labels.extend(x.group(0).lower() for x in signals.finditer(line))
            hits=sorted(set(x.group(0).lower() for x in signals.finditer(content)))
    counts[status]+=1
    byname=any(named.search(pathlib.PurePosixPath(x).name) for x in pp)
    ss=pathheads[(representative,s)]
    records.append(dict(blob=s,representative_path=representative,representative_commit=sorted(ss)[0],
        path_alias_count=len(pp),path_aliases=json.dumps(pp,ensure_ascii=False),bytes=sizes.get(s,''),
        read_status=status,filename_candidate=int(byname),title=title,
        verdict_line_signals=';'.join(sorted(set(verdict_labels))),body_signals=';'.join(hits),
        triage='REVIEW_REQUIRED' if byname or verdict_labels or hits or status!='READ' else 'NO_LEXICAL_HIT_RETAINED'))
proc.stdin.close()
if proc.wait()!=0: raise RuntimeError('git cat-file failed')
fields=['blob','representative_path','representative_commit','path_alias_count','path_aliases','bytes','read_status','filename_candidate','title','verdict_line_signals','body_signals','triage']
tsv('body_triage.tsv',fields,records)
summary=dict(snapshot_sha256=hashlib.sha256(snapshot).hexdigest(),branches=len(rows),unique_tips=len(heads),
    scanned_tree_entries=tree_entries,distinct_text_path_blob_pairs=len(pathheads),distinct_text_blobs=len(paths),
    selected_body_blobs=len(selected),read_status=dict(counts),
    filename_candidate_blobs=sum(r['filename_candidate'] for r in records),
    review_required=sum(r['triage']=='REVIEW_REQUIRED' for r in records),
    no_lexical_hit_retained=sum(r['triage']=='NO_LEXICAL_HIT_RETAINED' for r in records),
    scope='Pinned branch-tip trees, not every historical commit or external artifact. No verdict inferred from lexical hits. No raw source table contents exported.')
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
(out/'branch_snapshot.tsv').write_bytes(snapshot)
print(json.dumps(summary,indent=2))
