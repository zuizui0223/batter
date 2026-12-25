"""Copy the listed workflow files into one draft release and write down what each contains. Files are never unpacked to disk or run."""
import csv,hashlib,io,json,os,pathlib,subprocess,sys,time,urllib.parse,zipfile
REPO=os.environ['GITHUB_REPOSITORY']; TOKEN=os.environ['GH_TOKEN']; TAG='stored-files-20261225'; T=pathlib.Path(os.environ['RUNNER_TEMP'])
def api(*a,**k): return json.loads(subprocess.run(['gh','api',*a],check=True,capture_output=True,text=True,**k).stdout)
def pages(path,field=None):
    out=[]; n=1
    while True:
        x=api(f'{path}{"&" if "?" in path else "?"}per_page=100&page={n}'); x=x[field] if field else x; out+=x; n+=1
        if len(x)<100: return out
rel=[r for r in pages(f'repos/{REPO}/releases') if r['tag_name']==TAG]
if rel: rel=rel[0]; assert rel['draft'],'the release is public; stop'
else: rel=api('-X','POST',f'repos/{REPO}/releases','-f',f'tag_name={TAG}','-f','name=Stored workflow files, kept (draft)','-F','draft=true','-f','body=Copies of workflow files that would expire between 25 December 2026 and March 2027. Third-party data; check the terms of each source before making anything public.')
rid=rel['id']; have={a['name']:a for a in pages(f'repos/{REPO}/releases/{rid}/assets')}; log=[]; inv=[]; seen={}
def look(b,art,name,prefix='',depth=0):
    try: z=zipfile.ZipFile(io.BytesIO(b))
    except zipfile.BadZipFile: inv.append([art,name,prefix+'(not a zip)',len(b),'','','']); return
    for i in z.infolist():
        if i.is_dir(): continue
        f=i.filename; low=f.lower(); cols=rows=first=''
        try:
            if low.endswith(('.csv','.tsv','.txt')) and i.file_size<400_000_000:
                with z.open(i) as h:
                    head=h.readline(20000).decode('utf-8','replace').strip(); n=sum(c.count(b'\n') for c in iter(lambda:h.read(1<<20),b''))
                if not low.endswith('.txt') or '\t' in head: cols=head[:1500]; rows=n
                else: first=head[:200]
            elif low.endswith(('.json','.md')) and i.file_size<50_000_000: first=z.read(i)[:300].decode('utf-8','replace').replace('\n',' ')
            elif low.endswith('.xlsx') and i.file_size<100_000_000:
                import re; first='sheets: '+', '.join(re.findall(r'<sheet [^>]*?name="([^"]+)"',zipfile.ZipFile(io.BytesIO(z.read(i))).read('xl/workbook.xml').decode('utf-8','replace')))[:400]
        except Exception as e: first='could not read: '+type(e).__name__
        inv.append([art,name,prefix+f,i.file_size,rows,cols,first])
        if low.endswith('.zip') and depth<1 and i.file_size<300_000_000: look(z.read(i),art,name,prefix+f+' > ',depth+1)
L=list(csv.DictReader(open('tools/keep_list.csv')))
for k,r in enumerate(L):
    art,name=r['artifact_id'],r['name']; asset=''.join(c if c.isalnum() or c in '._-' else '-' for c in name)+f'__{art}.zip'; status=''; sha=''
    try:
        meta=api(f'repos/{REPO}/actions/artifacts/{art}'); dig=(meta.get('digest') or '').replace('sha256:','')
        if meta['expired']: status='expired before the copy'
        else:
            p=T/'a.zip'
            for t in range(4):
                with open(p,'wb') as h: c=subprocess.run(['gh','api',f'repos/{REPO}/actions/artifacts/{art}/zip'],stdout=h,stderr=subprocess.PIPE)
                b=p.read_bytes(); sha=hashlib.sha256(b).hexdigest()
                if c.returncode==0 and (not dig or dig==sha): break
                time.sleep(5*(t+1))
            else: raise RuntimeError('download failed')
            look(b,art,name)
            if sha in seen: status='same content as '+seen[sha]
            elif asset in have and have[asset]['state']=='uploaded' and have[asset]['size']==len(b): status='kept'; seen[sha]=asset
            else:
                if asset in have: subprocess.run(['gh','api','-X','DELETE',f'repos/{REPO}/releases/assets/{have[asset]["id"]}'],check=True)
                for t in range(5):
                    u=subprocess.run(['curl','-sS','-X','POST','-H','Authorization: Bearer '+TOKEN,'-H','Content-Type: application/zip','--data-binary','@'+str(p),f'https://uploads.github.com/repos/{REPO}/releases/{rid}/assets?name='+urllib.parse.quote(asset)],capture_output=True,text=True)
                    try: x=json.loads(u.stdout)
                    except ValueError: x={}
                    if x.get('state')=='uploaded' and x.get('size')==len(b) and x.get('digest','sha256:'+sha)=='sha256:'+sha: status='kept'; seen[sha]=asset; break
                    print('retry',asset,str(x)[:200],flush=True); time.sleep(20*(t+1))
                else: raise RuntimeError('upload failed')
                time.sleep(.8)
    except Exception as e: status='FAILED: '+str(e)[:150]
    log.append([art,name,r['expires'],r['branch'],len(b) if status.startswith(('kept','same')) else '',sha,asset if status=='kept' else '',status]); print(k+1,len(L),name,status,flush=True)
for f,h,x in (('legacy/KEPT_FILES.csv',['artifact_id','name','expires','branch','bytes','sha256','file_in_release','status'],log),('legacy/KEPT_FILES_CONTENTS.csv',['artifact_id','name','file','bytes','rows','columns','first_words'],inv)):
    with open(f,'w',newline='') as o: w=csv.writer(o,lineterminator='\n'); w.writerow(h); w.writerows(x)
bad=[x for x in log if x[-1].startswith('FAILED')]; print('kept',sum(x[-1]=='kept' for x in log),'same',sum(x[-1].startswith('same') for x in log),'expired',sum(x[-1].startswith('expired') for x in log),'failed',len(bad))
