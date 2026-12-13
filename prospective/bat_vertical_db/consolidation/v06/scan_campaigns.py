#!/usr/bin/env python3
"""Scan branch-tip trees, deduplicated small textual blobs, for candidate campaign identifiers."""
import subprocess,json,re,os,pathlib
out=pathlib.Path("branch_campaign_receipt");out.mkdir(exist_ok=True)
env=dict(os.environ,GIT_NO_LAZY_FETCH="1")
def run(args,**kwargs):return subprocess.run(["git",*args],env=env,check=True,stdout=subprocess.PIPE,**kwargs).stdout
refs=run(["for-each-ref","--format=%(refname) %(objectname)","refs/remotes/origin"]).decode().splitlines()
trees={};locations={};skipped=0;errors=[]
ext=re.compile(r"\.(?:md|txt|csv|tsv|json|jsonl|ya?ml|py|r|cjs|js|toml|bib|rst|qmd|rmd)$",re.I)
terms=re.compile(rb"guaribas|tede/4132|nunes[_ -]?(?:2013|2012_2013)|hannah larissa",re.I)
for line in refs:
    ref,sha=line.split(" ",1)
    if ref.endswith("/HEAD"):continue
    try:tree=run(["rev-parse",sha+"^{tree}"]).decode().strip()
    except subprocess.CalledProcessError as e:errors.append(ref+": missing tree");continue
    trees.setdefault(tree,[]).append(ref)
for tree,rr in trees.items():
    try:raw=run(["ls-tree","-rz",tree])
    except subprocess.CalledProcessError:errors.append(tree+": missing tree");continue
    for row in raw.split(b"\0"):
        if not row:continue
        meta,p=row.split(b"\t",1);mode,kind,sha=meta.decode().split()
        path=p.decode("utf8","replace")
        if kind!="blob" or not ext.search(path):continue
        key=sha
        v=locations.setdefault(key,{"paths":set(),"trees":set()});v["paths"].add(path);v["trees"].add(tree)
shas=sorted(locations)
proc=subprocess.Popen(["git","cat-file","--batch-check=%(objectname) %(objecttype) %(objectsize)"],stdin=subprocess.PIPE,stdout=subprocess.PIPE,env=env)
raw,_=proc.communicate(("\n".join(shas)+"\n").encode())
if proc.returncode:raise RuntimeError("batch check failed")
eligible=[];missing=0;oversize=0
for line in raw.decode().splitlines():
    a=line.split()
    if len(a)!=3:missing+=1;continue
    if int(a[2])>524288:oversize+=1;continue
    eligible.append(a[0])
p=subprocess.Popen(["git","cat-file","--batch"],stdin=subprocess.PIPE,stdout=subprocess.PIPE,env=env)
hits=[];read=0
for sha in eligible:
    p.stdin.write((sha+"\n").encode());p.stdin.flush()
    h=p.stdout.readline().split()
    if len(h)!=3:missing+=1;continue
    b=p.stdout.read(int(h[2]));p.stdout.read(1);read+=1
    if terms.search(b):
        v=locations[sha];branches=sorted({r for t in v["trees"] for r in trees[t]})
        hits.append(dict(blob=sha,paths=sorted(v["paths"]),branches=branches,matched_terms=sorted({x.decode("ascii","replace").lower() for x in terms.findall(b)})))
p.stdin.close();p.stdout.close();p.wait()
other=[h for h in hits if any("bat-vertical-db-original-recovery-" not in b and "bat-vertical-db-consolidation-" not in b for b in h["branches"])]
result=dict(status="BOUNDED_BRANCH_TIP_TEXT_SCAN",branch_count=sum(map(len,trees.values())),unique_tip_trees=len(trees),text_blob_candidates=len(shas),read_blobs=read,missing_blobs=missing,oversize_blobs=oversize,errors=errors,hit_blobs=len(hits),outside_staging_hit_blobs=len(other),outside_staging_hits=other,limits=["branch tips only, no deleted historical paths","text extensions and <=512 KiB only, no PDFs/binary/compressed files","literal identifier matches, not full semantic campaign matching","staging branches excluded only for separate reporting"])
(out/"scan_receipt.json").write_text(json.dumps(result,indent=2)+"\n");(out/"all_hits.json").write_text(json.dumps(hits,indent=2)+"\n")
print("CAMPAIGN_SCAN "+json.dumps({k:v for k,v in result.items() if k!="outside_staging_hits"}),flush=True)
for h in other[:30]:print("OTHER_HIT "+json.dumps(h),flush=True)
