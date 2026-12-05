"""E9 bounded, source-pinned four-taxon acquisition and same-campaign gap refresh."""
from pathlib import Path
import sys, json, hashlib, urllib.request, urllib.parse, io, zipfile, csv, collections, re, math
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from openpyxl import load_workbook
here=Path(__file__).resolve().parent
out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
archive=Path(sys.argv[1])
targets=['molossus_rufus','cormura_brevirostris','peropteryx_kappleri','molossus_molossus']
sha=lambda b:hashlib.sha256(b).hexdigest()
def gitsha(p):
    b=p.read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def pin(p,s):
    assert gitsha(p)==s,(p,s);return p
def norm(s):return re.sub(r'[.\s]+','_',str(s).strip().casefold())
assert sha(archive.read_bytes())=='4082b14bbfa6829a47a2b933da4861d499d67babec2b1480e344aa85ea4185f1'
old=json.loads(pin(here/'JDF29_KNOWLEDGE_GAP_RESULT_20261205.json','5f085bf8d15a6d80006599cd16e0932610088d8b').read_text())
pp=pin(here.parent/'other_axes/nouragues_counts.csv','f12c522c7c874d6a4f6547dbed089b05fd9eb203')
pin(here.parent/'other_axes/prepare.py','67a76ef1c8b615429e9fdbb85c8fc75c996cb7c5')
lag=here.parents[2]/'foraging_transfer/lagged_activity'
fp=pin(lag/'file_positions.csv.gz','b95537013559898fc7dc391c6f24c2fbc582303a')
wp=pin(lag/'recording_checked/paired_windows.csv.gz','3e46cc068927af121028775334eda98d9fb58029')
# Verify already archived paired counts independently of remote acquisition.
paired=pd.read_csv(pp);assert not paired.duplicated(['station','date','hour','species']).any()
assert (paired[['low','high']]>=0).all().all()
windows=pd.read_csv(wp).query("landscape=='Nouragues'")
keys=['station','date','hour'];w=windows[keys].drop_duplicates()
assert len(w)==124 and w.date.nunique()==9
assert len(paired.merge(w,on=keys,validate='many_to_one'))==len(paired)
pmap=paired.groupby('species')[['low','high']].sum()
assert tuple(pmap.loc['molossus_molossus'])==(0,9)
assert tuple(pmap.loc['cormura_brevirostris'])==(4,269)
assert tuple(pmap.loc['peropteryx_kappleri'])==(237,1072)
source=pd.read_csv(pin(here.parent/'field_inventory.csv','e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d'))
prior=source.query("forest=='Nouragues' and method=='acoustic'")
assert len(prior)==6 and not prior.species.eq('molossus_molossus').any()
for r in prior.itertuples():assert tuple(pmap.loc[r.species])==(r.low,r.high)
# Request receipts preserve errors instead of retrying access-denied endpoints.
def get(r,key,url,limit=4*1024**2):
    x={'url':url};r.setdefault('requests',{})[key]=x
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic source reproducibility audit','Accept':'*/*'}),timeout=40) as f:
            b=f.read(limit+1)
            if len(b)>limit:raise ValueError('bounded size exceeded')
            x.update(http=f.status,bytes=len(b),sha256=sha(b));return b
    except Exception as e:
        x['error']=type(e).__name__+': '+str(e)[:220];return None
def jget(r,k,url):
    b=get(r,k,url)
    return json.loads(b) if b is not None else {}
def verified(b,algorithm,digest):
    if b is None:return False
    assert hashlib.new(algorithm,b).hexdigest().lower()==digest.lower(),(algorithm,digest)
    return True
def schema(df):
    return {'rows':len(df),'columns':[str(c) for c in df.columns],
            'nonempty':{str(c):int(df[c].notna().sum()) for c in df.columns}}
def zenodo():
    r={'campaign':'Nouragues 2018','same_campaign':True,'paired_windows':124,'nights':9,
       'prior_inventory_species':prior.species.tolist(),
       'archived_paired_all_species':{n:{k:int(v) for k,v in z.items()} for n,z in pmap.to_dict('index').items()}}
    files=[(4265167,'Bats.csv','8c5b8fa181096759996b77f2ae17bed8'),
           (4265167,'Bats_Unconsolidated.csv','0243272c2ca4a4029c8c7c37ec1a4c2c'),
           (4265167,'Headers.txt','3df46e61fa3ef867b1d729fd4e69f55c'),
           (4265167,'Headers_Unconsolidated.txt','fd043d09dd669edc49a422129a325ac3'),
           (13883739,'FrenchGuianaBatIDs.csv','1f892d21bb2e8f7fa85a739636e6236f')]
    r['files']={}
    mapping={'cen1':'centronycteris_maximiliani','corbre':'cormura_brevirostris','mol1':'molossus_molossus',
      'myorip':'myotis_riparius','perkap':'peropteryx_kappleri','permac':'peropteryx_macrotis','pertri':'peropteryx_trinitatis',
      'pteali':'pteronotus_alitonus','ptegym':'pteronotus_gymnonotus','pterub':'pteronotus_rubiginosus',
      'sacbil':'saccopteryx_bilineata','sacgym':'saccopteryx_gymnura','saclep':'saccopteryx_leptura'}
    for rid,n,dig in files:
        b=get(r,n,f'https://zenodo.org/records/{rid}/files/'+urllib.parse.quote(n)+'?download=1')
        if b is None:continue
        assert verified(b,'md5',dig)
        (out/('source_'+n)).write_bytes(b)
        if n.endswith('.txt'):
            r['files'][n]={'md5':dig,'text':b.decode('utf-8',errors='replace')[:4500]};continue
        # Original exports have mixed text encodings. Strict reversible decoding; no label repair.
        try:
            txt=b.decode('utf-8-sig');enc='utf-8-sig' if b.startswith(b'\xef\xbb\xbf') else 'utf-8'
        except UnicodeDecodeError:
            try:txt=b.decode('cp1252');enc='cp1252'
            except UnicodeDecodeError:txt=b.decode('latin-1');enc='latin-1'
        assert txt.encode(enc)==b
        df=pd.read_csv(io.StringIO(txt),low_memory=False);r['files'][n]={'md5':dig,'encoding':enc,**schema(df)}
        cols={str(c).casefold():c for c in df.columns}
        if 'manual_id' in cols and 'position_color' in cols:
            df['label']=df[cols['manual_id']].astype(str).str.lower()
            df['layer']=df[cols['position_color']].astype(str).str.split('.').str[0].str.lower()
            r['files'][n]['literal_code_layer_counts']={k:{str(a):int(v) for a,v in g.layer.value_counts().items()} for k,g in df.groupby('label')}
            if n=='Bats_Unconsolidated.csv':
                mat=df.groupby(['label','layer']).size().unstack(fill_value=0)
                for k,want in [('corbre',(10,379)),('perkap',(280,1264)),('mol1',(0,20))]:
                    got=tuple(int(mat.reindex(columns=['below','above'],fill_value=0).loc[k,c]) for c in ['below','above']);assert got==want,(k,got,want)
                r['table1_verified']=True
                # reproduce the already-existing fixed paired-window rule, no new independent campaign
                df['species']=df.label.map(mapping);df=df.dropna(subset=['species'])
                labels=pd.read_csv(fp)
                df=df.merge(labels,left_on=['IN.FILE','Position_color'],right_on=['file','position'],how='left',validate='many_to_one')
                assert df.unique_match.notna().all()
                df=df[df.unique_match].copy()
                df[['layer','station']]=df.position.str.split('.',regex=False,expand=True)
                df['timestamp']=pd.to_datetime(df.DATE+' '+df.TIME,format='%d/%m/%Y %H:%M:%S').dt.floor('h')
                ww=w.copy();ww['timestamp']=pd.to_datetime(ww.date)+pd.to_timedelta(ww.hour+24*(ww.hour<12),unit='h')
                events=df.merge(ww,on=['station','timestamp'],validate='many_to_one')
                key=keys+['species'];a=events.groupby(key+['layer']).size().unstack(fill_value=0).reset_index().rename(columns={'below':'low','above':'high'})
                cmp=a.merge(paired,on=key,how='outer',indicator=True,suffixes=('_raw','_archived'),validate='one_to_one')
                assert cmp._merge.eq('both').all()
                assert (cmp.low_raw==cmp.low_archived).all() and (cmp.high_raw==cmp.high_archived).all()
                r['paired_replay']={'rows':len(cmp),'events':int(a.low.sum()+a.high.sum()),'exact':True}
        # Annotation 2024 release may have another schema; inspect literal ID-like columns without inferring taxa.
        else:
            r['files'][n]['label_census']={str(c):{str(k):int(v) for k,v in df[c].astype(str).value_counts().head(70).items()} for c in df.columns if re.search('species|manual|taxon|position|layer|strat|^id$',str(c),re.I) and df[c].nunique()<=100}
    r['status']='FRESH_SOURCE_REPLAY' if r.get('paired_replay',{}).get('exact') else 'ARCHIVED_PAIRED_RECORD_VERIFIED_REMOTE_ACCESS_LIMIT'
    return r
base='https://datadryad.org'
def href(j,k):
    s=j.get('_links',{}).get(k,{}).get('href','');return urllib.parse.urljoin(base,s) if s else ''
def manifest(r,doi):
    m=jget(r,'metadata',base+'/api/v2/datasets/doi%3A'+urllib.parse.quote(doi,safe=''))
    if not m:return None,[]
    r['title']=m.get('title')
    u=href(m,'stash:versions');assert u.startswith(base+'/api/')
    vv=jget(r,'versions',u).get('_embedded',{}).get('stash:versions',[])
    vv=[x for x in vv if x.get('versionNumber') is not None and x.get('publicationDate')]
    if not vv:return None,[]
    v=max(vv,key=lambda x:int(x['versionNumber']));vid=v.get('id') or href(v,'self').rsplit('/',1)[-1]
    r['version']={'id':vid,'number':v['versionNumber'],'date':v['publicationDate']}
    u=href(v,'stash:files') or base+f'/api/v2/versions/{vid}/files';assert u.startswith(base+'/api/')
    ff=jget(r,'manifest',u).get('_embedded',{}).get('stash:files',[])
    r['manifest']=[{k:f.get(k) for k in ['path','size','digest','digestType']} for f in ff]
    return v,ff
def individual(r,f,cap):
    url=href(f,'stash:download')
    if not url:
        u=href(f,'self')
        if u and re.search(r'/api/v2/files/\d+$',u):url=u+'/download'
    if not url or not url.startswith(base+'/api/'):
        r.setdefault('missing_individual_links',[]).append(f['path']);return None
    b=get(r,f['path'],url,cap)
    if b is None:return None
    assert len(b)==int(f['size']) and verified(b,str(f['digestType']).lower().replace('-',''),f['digest'])
    return b
def panama():
    r={'doi':'10.5061/dryad.q88pm45','study':'Symes et al. BCI 2018','status':'NO_ADMITTED_TARGET_SPECIES'}
    v,ff=manifest(r,r['doi']);r['sheets']={}
    for f in ff:
        n=Path(f['path']).name
        if not n.lower().endswith('.xlsx') or int(f['size'])>=1024**2:continue
        b=individual(r,f,1024**2)
        if b is None:continue
        wb=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        r['sheets'][n]={}
        for sh in wb:
            rows=[a for a in sh.values if any(x is not None for x in a)]
            if not rows:continue
            labels=[str(x) if x is not None else '' for x in rows[0]]
            values={}
            for i,c in enumerate(labels):
                if re.search(r'bat|species|taxon|genus|family|height|site|tree|location|strat|record|pass',c,re.I):
                    counts=collections.Counter(str(x[i]).strip() for x in rows[1:] if i<len(x) and x[i] is not None)
                    values[f'{i}:{c}']={'nonempty':sum(counts.values()),'distinct':len(counts),'levels':dict(counts) if len(counts)<=100 else None}
            hits=collections.Counter(norm(x) for row in rows for x in row if x is not None and norm(x) in targets)
            r['sheets'][n][sh.title]={'rows_including_header':len(rows),'columns':labels,'key_census':values,'exact_target_text_cell_counts':dict(hits)}
    r['status']='SMALL_TABLES_AUDITED_NOT_PAIRED_SPECIES_SURVEY' if r['sheets'] else 'INDIVIDUAL_FILE_ACCESS_STOP'
    return r
def bdffp():
    r={'doi':'10.5061/dryad.2bvq83bq4','study':'Lopez-Baucells et al. 2021 survey optimization','status':'SCHEMA_STOP'}
    v,ff=manifest(r,r['doi'])
    if not v or not ff:return r
    if sum(int(f['size']) for f in ff)>60*1024**2:r['status']='SIZE_STOP';return r
    url=href(v,'stash:download') or base+'/api/v2/versions/'+str(r['version']['id'])+'/download'
    assert url.startswith(base+'/api/')
    b=get(r,'archive',url,60*1024**2)
    if b is None or not zipfile.is_zipfile(io.BytesIO(b)):r['status']='ARCHIVE_ACCESS_STOP';return r
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None and sum(x.file_size for x in z.infolist())<=80*1024**2
        files={Path(x.filename).name:x for x in z.infolist() if not x.is_dir()}
        assert set(files)=={Path(f['path']).name for f in ff}
        for f in ff:
            n=Path(f['path']).name;raw=z.read(files[n]);assert len(raw)==int(f['size']) and verified(raw,str(f['digestType']).lower().replace('-',''),f['digest'])
            if n.lower().startswith('readme'):r['readme']=raw.decode('utf-8',errors='replace')[:5000]
            if n.lower().endswith('.csv'):
                df=pd.read_csv(io.BytesIO(raw),sep=';',low_memory=False)
                assert set(['Location','Type','Size','Habitat','Date','Hour_12','Species'])<=set(df.columns)
                r['table']=schema(df)
                r['table']['label_census']={str(c):{str(k):int(v) for k,v in df[c].astype(str).value_counts().head(100).items()} for c in df.columns if re.search('species|sonotype|height|layer|strat|habitat|method|position',str(c),re.I) and df[c].nunique()<=100}
                r['table']['explicit_height_fields']=[str(c) for c in df.columns if re.search('height|layer|strat|canopy|understor|above.?ground',str(c),re.I)]
                r['table']['target_literal_counts']={s:int((df.Species.map(norm)==s).sum()) for s in targets}
        r['status']='ORIGINAL_ARCHIVE_AUDITED'
    return r
def guard(f):
    try:return f()
    except Exception as e:return {'status':'PARSE_STOP','error':type(e).__name__+': '+str(e)[:350]}
# Recompute previous archive coverage regardless of remote source access; preserve exact prior geometry.
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    m={Path(n).name:n for n in z.namelist() if not n.endswith('/')}
    cells=pd.read_csv(z.open(m['cell_gaps.csv.gz']),compression='gzip')
    coords=pd.read_csv(z.open(m['source_coordinates.csv']))
assert len(cells)==17007 and not cells.duplicated(['row','col']).any()
parents,inv,cnt=np.unique(cells[['parent_row','parent_col']].values,axis=0,return_inverse=True,return_counts=True)
M=len(parents);assert M==481
s=coords.loc[coords.forest=='Nouragues'];assert len(s)==1
def distance(lat,lon):
    a,b=np.radians(cells.lat.values),np.radians(cells.lon.values);c,d=np.radians([lat,lon])
    return 2*6371.0088*np.arcsin(np.sqrt(np.clip(np.sin((a-c)/2)**2+np.cos(a)*np.cos(c)*np.sin((b-d)/2)**2,0,1)))
dist=distance(float(s.lat.iloc[0]),float(s.lon.iloc[0]))
assert np.isfinite(dist).all()
def parent_mean(v):return np.bincount(inv,weights=v,minlength=M)/cnt
def frac(v):return {'native':float(v.mean()),'parent_equal':float(parent_mean(v.mean(1)).mean())}
coverage={};frames=cells[['row','col','lat','lon','parent_row','parent_col']].copy()
replay=0.
for p in ['X','U']:
    species=cells[[f'{p}_priority_{j}' for j in range(1,4)]].values
    c=cells[[f'{p}_capture_{j}_km' for j in range(1,4)]].fillna(np.inf).values
    a=cells[[f'{p}_acoustic_{j}_km' for j in range(1,4)]].fillna(np.inf).values
    updated=np.where(species=='molossus_molossus',np.minimum(a,dist[:,None]),a)
    for R in [100,250,500,1000]:
        pre=np.minimum(c,a)<=R;post=np.minimum(c,updated)<=R
        oldstat=old['summary']['either_method_primary'][f'{p}_3_{R}']['covered']
        v=frac(pre);replay=max(replay,max(abs(v[k]-oldstat[k]) for k in v))
        assert not (pre&~post).any()
        new=post&~pre
        coverage[f'{p}_{R}']={'old':v,'new':frac(post),'added_slots':int(new.sum()),'added_cells':int(new.any(1).sum()),
             'old_all3':int(pre.all(1).sum()),'new_all3':int(post.all(1).sum()),
             'old_none':int((~pre).all(1).sum()),'new_none':int((~post).all(1).sum()),
             'added_acoustic_only_slots':int(((updated<=R)&(a>R)).sum())}
        if R==250:
            frames[p+'_new_covered_slots']=post.sum(1);frames[p+'_added_slots']=new.sum(1)
    for j in range(3):frames[f'{p}_updated_acoustic_{j+1}_km']=np.where(np.isfinite(updated[:,j]),updated[:,j],np.nan)
assert replay<1e-12
frames.to_csv(out/'updated_evidence.csv.gz',index=False)
with ThreadPoolExecutor(max_workers=3) as pool:
    z,b,d=pool.map(guard,[zenodo,panama,bdffp])
report={'status':'SOURCE_AUDIT_AND_SAME_CAMPAIGN_GAP_REFRESH','new_independent_landscapes_admitted':0,'same_campaign_supplement':{'forest':'Nouragues','species':'molossus_molossus','low':0,'high':9,'paired_windows':124,'nights':9,'source_blob':gitsha(pp),'not_new_replication':True},'n_cells':len(cells),'n_parents':M,'coverage':coverage,'replay_error':replay,'nouragues':z,'panama':b,'bdffp':d}
(out/'result.json').write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False))
# Log compact source-level result; omit long individual tables and text. Full data receipt retained.
print('JDF29_PRIORITY_RECOVERY '+json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True)
