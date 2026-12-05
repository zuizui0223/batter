"""Separate, frozen categorical acoustic observation diagnostic."""
import csv,io,json,hashlib,zipfile,sys,urllib.request,urllib.parse,math,collections,statistics
from pathlib import Path
sha=lambda b:hashlib.sha256(b).hexdigest()
b=Path(sys.argv[1]).read_bytes()
assert sha(b)=="671ab124e61a3149d0fd7aec0099c9c3aec451f4459b2c3b90af442764b04473"
z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
def table(raw):
    t=raw.decode('utf-8-sig')
    return list(csv.DictReader(io.StringIO(t),dialect=csv.Sniffer().sniff(t[:10000],delimiters=",;\t")))
m=[x for x in z.namelist() if Path(x).name=="erasmy_species_act.csv"];assert len(m)==1
raw=z.read(m[0]);assert sha(raw)=="4c15238f71d03c29ea431cd1c213e5d1482c24af6c9452d46c37d6b9223668d7"
s=table(raw)
mapping={'Pnat':'Pipistrellus nathusii','Ppyg':'Pipistrellus pygmaeus','Vmur':'Vespertilio murinus','Mnat':'Myotis nattereri','Mdas':'Myotis dasycneme','Bbar':'Barbastella barbastellus','Mdau':'Myotis daubentonii','Ppip':'Pipistrellus pipistrellus','Enil':'Eptesicus nilssonii','Nlei':'Nyctalus leisleri','Nnoc':'Nyctalus noctula','Eser':'Eptesicus serotinus','Malc':'Myotis alcathoe'}
needed={(c,h) for c in ('closed canopy','gap') for h in ('high','low')}
groups=collections.defaultdict(dict)
for r in s:
    if r['plot_def']=='E1':continue
    k=(r['plot_def'],r['date']);j=(r['structure'],r['height'])
    assert j not in groups[k]
    groups[k][j]=r
complete={k:v for k,v in groups.items() if needed<=set(v)}
plots=sorted({k[0] for k in groups})
o={'status':'SUPPORT_ONLY','source_zip_sha256':sha(b),'excluded_plot':'E1','plots':plots,'nonE1_plot_dates':len(groups),'complete_four_detector_dates':len(complete),'complete_six_detector_dates':sum(len(v)==6 for v in complete.values()),'matched_dates_by_plot':{p:sum(k[0]==p for k in complete) for p in plots},'species_mapping':mapping,'limits':['same campaign, non-E1 only','categorical forest structure not continuous vertical foliage','acoustic activity, not abundance or true height','no main model promotion']}
def save():
    d=Path('jdf29_temperate_diagnostic');d.mkdir(exist_ok=True)
    (d/'receipt.json').write_text(json.dumps(o,indent=2,allow_nan=False))
    print('JDF29_TEMPERATE_RESULT',json.dumps(o,allow_nan=False),flush=True)
try:
    def get(url,cap=30*1024**2):
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public-data verification','Accept':'*/*'}),timeout=45) as r:
            b=r.read(cap+1);assert len(b)<=cap
            return b
    base='https://datadryad.org'
    doi='10.5061/dryad.tmpg4f4xm'
    def obj(url):return json.loads(get(url,2*1024**2))
    def href(j,k):
        v=j.get('_links',{}).get(k,{}).get('href','')
        return urllib.parse.urljoin(base,v) if v else ''
    md=obj(base+'/api/v2/datasets/doi%3A'+urllib.parse.quote(doi,safe=''))
    vv=obj(href(md,'stash:versions')).get('_embedded',{}).get('stash:versions',[])
    vv=[x for x in vv if x.get('versionNumber') is not None and x.get('publicationDate')]
    v=max(vv,key=lambda x:int(x['versionNumber']))
    vid=v.get('id') or href(v,'self').rsplit('/',1)[-1]
    url=href(v,'stash:files') or base+'/api/v2/versions/'+str(vid)+'/files'
    ff=obj(url).get('_embedded',{}).get('stash:files',[])
    want='conenna_et_al_2021_trait_data_csv.csv'
    f=[x for x in ff if x['path']==want];assert len(f)==1
    digest="5c21f59c45b970047edf040a9702cbdf72c8cf5a5aa8c4f3da62d41e19826023"
    assert f[0]['digest']==digest
    url=href(v,'stash:download') or base+'/api/v2/versions/'+str(vid)+'/download'
    assert url.startswith(base+'/api/')
    zz=get(url);cz=zipfile.ZipFile(io.BytesIO(zz));assert sum(x.file_size for x in cz.infolist())<50*1024**2 and cz.testzip() is None
    ff=[x for x in cz.namelist() if Path(x).name==want];assert len(ff)==1
    raw=cz.read(ff[0]);assert sha(raw)==digest
    t=table(raw);o['trait_source']={'doi':doi,'version':vid,'archive_sha256':sha(zz),'member_sha256':sha(raw),'columns':list(t[0])}
    assert {'Binomial2019','peak.f'}<=set(t[0])
    by=collections.defaultdict(list)
    for r in t:by[r['Binomial2019'].strip().casefold()].append(r)
    trait={}
    for code,name in mapping.items():
        a=by[name.casefold()]
        if len(a)!=1:continue
        try:pf=float(a[0]['peak.f'])
        except (ValueError,TypeError):continue
        if not math.isfinite(pf) or pf<=0:continue
        trait[code]={'name':name,'PF_kHz':pf,'PF_ref':a[0].get('peak.f_ref','')}
    o['traits']=trait;o['unmatched_codes']=sorted(set(mapping)-set(trait))
    assert len(trait)>=3
    x={k:math.log(r['PF_kHz']) for k,r in trait.items()}
    mean=statistics.mean(x.values());sd=statistics.pstdev(x.values());x={k:(v-mean)/sd for k,v in x.items()}
    def slope(d):
        if len(d)<2:return None
        mx=statistics.mean(x[k] for k in d);my=statistics.mean(d.values())
        v=sum((x[k]-mx)**2 for k in d)
        return sum((x[k]-mx)*(y-my) for k,y in d.items())/v if v>0 else None
    def fd(high,low):
        H=sum(high.values());L=sum(low.values())
        if min(H,L)<=0:return None
        q=H/(H+L)
        muH=sum(high[k]*x[k] for k in x)/H;muL=sum(low[k]*x[k] for k in x)/L
        mu=q*muH+(1-q)*muL
        var=sum((high[k]+low[k])*(x[k]-mu)**2 for k in x)/(H+L)
        if var<=0:return None
        return {'signed_mu':muH-muL,'between_share':q*(1-q)*(muH-muL)**2/var,'upper_share':q,'H':H,'L':L}
    o['per_plot']={}
    for p in plots:
        matched=[v for k,v in complete.items() if k[0]==p]
        counts={c:{h:{k:sum(float(v[(c,h)][k]) for v in matched) for k in x} for h in ('high','low')} for c in ('closed canopy','gap')}
        assert all(v>=0 and math.isfinite(v) for c in counts.values() for h in c.values() for v in h.values())
        valid={}
        for k in x:
            Hc=counts['closed canopy']['high'][k];Lc=counts['closed canopy']['low'][k];Hg=counts['gap']['high'][k];Lg=counts['gap']['low'][k]
            valid[k]={'closed_total':Hc+Lc,'gap_total':Hg+Lg,'contrast':math.log((Hc+.5)/(Lc+.5))-math.log((Hg+.5)/(Lg+.5))}
        strict={k:v['contrast'] for k,v in valid.items() if min(v['closed_total'],v['gap_total'])>=5}
        sparse={k:v['contrast'] for k,v in valid.items() if min(v['closed_total'],v['gap_total'])>0}
        fc=fd(counts['closed canopy']['high'],counts['closed canopy']['low']);fg=fd(counts['gap']['high'],counts['gap']['low'])
        o['per_plot'][p]={'dates':len(matched),'strict_n':len(strict),'strict_slope':slope(strict) if len(strict)>=5 else None,'sparse_n':len(sparse),'sparse_slope':slope(sparse) if len(sparse)>=3 else None,'species':valid,'closed':fc,'gap':fg,'delta_fd':fc['between_share']-fg['between_share'] if fc and fg else None,'delta_signed':fc['signed_mu']-fg['signed_mu'] if fc and fg else None}
    def summary(key):
        a=[v[key] for v in o['per_plot'].values() if v[key] is not None]
        return {'n_plots':len(a),'mean':statistics.mean(a) if a else None,'median':statistics.median(a) if a else None,'negative':sum(v<0 for v in a),'positive':sum(v>0 for v in a)}
    o['summary']={k:summary(k) for k in ('strict_slope','sparse_slope','delta_fd','delta_signed')}
    o['status']='COMPLETE_CATEGORICAL_DIAGNOSTIC_NOT_JDF29_VALIDATION'
    o['strict_plot_gate_met']=o['summary']['strict_slope']['n_plots']>=6
except Exception as e:
    o['status']='TRAIT_OR_ANALYSIS_STOP';o['error']=type(e).__name__+': '+str(e)[:200]
save()
