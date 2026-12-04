"""Independent reconstruction: Poppler layout, explicit pair coefficients, exact subsets."""
import csv,io,math,itertools,re,subprocess,tempfile,hashlib,json,sys,zipfile,pathlib
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parent;D=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path('/mnt/data');O=R/'results';receipt=json.loads((O/'receipt.json').read_text())
n=0;err=0.
def eq(a,b,t=1e-10):
 global n,err
 a=np.asarray(a,float);b=np.asarray(b,float);assert a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),(a,b);ok=np.isfinite(a)&np.isfinite(b);e=float(np.max(abs(a[ok]-b[ok]))) if ok.any() else 0.;assert e<=t,(a,b,e);n+=a.size;err=max(err,e)
def read(name):return pd.read_csv(O/name)
def z(name):
 p=D/name;assert hashlib.sha256(p.read_bytes()).hexdigest()==receipt['pins'][name];a=zipfile.ZipFile(p);assert a.testzip() is None;return a
source=z('fd22-public-source-intake.zip');inv=read('inventory.csv');a=read('appel_margins.csv').set_index('label');seen=set()
# Separate layout text extraction and explicit column tests; no production import.
with tempfile.TemporaryDirectory() as td:
 for name in ['appel','macswiney']:
  p=pathlib.Path(td)/(name+'.pdf');p.write_bytes(source.read(name+'.pdf'));pages=subprocess.check_output(['pdftotext','-layout',str(p),'-']).decode().split('\f')
  if name=='appel':
   for line in (pages[5]+'\n'+pages[6].split('Number of species')[0]).splitlines():
    if not re.match(r'^\s{15}[A-Z]',line):continue
    g=line[83:115].strip();m=re.fullmatch(r'(Aerial insectivore|Gleaning insectivore|Frugivore|Nectarivore|Carnivore)',g)
    if not m:continue
    tokens=line[15:80].split();label=' '.join(tokens[:3] if tokens[1]=='io/Lasiurus' else tokens[:2]);assert label in a.index,label
    def field(s):
     x=s.strip();return (0,0) if not x else tuple(int(i.replace(',','')) for i in re.fullmatch(r'([\d,]+) \((\d+)\)',x).groups())
    c,cp=field(line[115:130]);ac,ap=field(line[130:]);eq([c,ac,cp,ap],a.loc[label,['capture','acoustic','cplots','aplots']]);seen.add(label)
   assert len(seen)==len(a)==60,(len(seen),len(a))
  else:
   g=inv[(inv.study=='MacSwiney')&(inv.context!='ALL')];seen=set()
   for line in pages[3].splitlines():
    if not line.startswith('  ') or len(line)<49:continue
    t=line[:49].strip();fields=[line[l:h].strip() for l,h in [(49,77),(77,106),(106,134),(134,160)]]
    if not t or not any(fields) or not all(f in ['','C','A','C, A'] for f in fields):continue
    label=t.strip('*†‡§');assert label in set(g.label),label
    for ctx,v in zip(['CENPAST','PAST','CENFOR','FOR'],fields):
     rr=g[(g.context==ctx)&(g.label==label)];assert len(rr)==int(bool(v));
     if v:eq([bool(rr.C.iloc[0]),bool(rr.A.iloc[0])],['C' in v,'A' in v]);seen.add((label,ctx))
   assert len(seen)==len(g),(len(seen),len(g))
# Archived source overlap; reconstruct independently via dictionaries.
f=list(csv.DictReader(io.StringIO(z('fd21-pinned-forest-input.zip').read('field_match.csv').decode())));look={(r['forest'],r['species'],r['method']):r for r in f};assert len(look)==332
for ss in read('archived_summary.csv').itertuples():
 p=ss.pc;w={}
 for forest,species,method in look:
  if method!='capture' or (forest,species,'acoustic') not in look:continue
  c=look[forest,species,'capture'];a0=look[forest,species,'acoustic'];v=[int(c['low']),int(c['high']),int(a0['low']),int(a0['high'])]
  if min(sum(v[:2]),sum(v[2:]))<ss.cut or (p==0 and min(v)==0):continue
  w.setdefault(forest,{})[species]=[math.log((v[1]+p)/((v[0]+p)*float(c['effort_ratio']))),math.log((v[3]+p)/((v[2]+p)*float(a0['effort_ratio'])))]
 vv=[q for m in w.values() for q in m.values()];ds=[.5 if abs(c[0]-a[0])<1e-12 or abs(c[1]-a[1])<1e-12 else float((c[0]-a[0])*(c[1]-a[1])>0) for m in w.values() for c,a in itertools.combinations(m.values(),2)]
 eq([len(w),len(vv),len(set().union(*(set(m) for m in w.values()))),sum(np.sign(v[0])==np.sign(v[1]) for v in vv),len(ds),float(np.mean(ds)) if ds else np.nan],[ss.forests,ss.matched,ss.unique_taxa,ss.sign_agree,ss.pairs,ss.pair_agreement])
# Independent roster counts, strict domain support, physical traits.
for s in read('inventory_support.csv').itertuples():
 g=inv[(inv.study==s.study)&(inv.context==s.context)];g=g if s.roster=='all_labels' else g[g[s.roster]];C={x.label for x in g.itertuples() if x.C};A={x.label for x in g.itertuples() if x.A};U=C|A;eq([len(C),len(A),len(C&A),len(U),len(C&A)/len(U) if U else np.nan],[s.C,s.A,s.both,s.union,s.jaccard])
npz=np.load(io.BytesIO(z('bat_vertical_fd_FD2.zip').read('results/relative_profiles_and_fd.npz')));names=list(npz['species']);sc=list(npz['scenario_names']);tr=pd.read_csv(z('crane-physical-lsa-crosswalk.zip').open('primary_LSA_physical.csv'));tr.index=tr['scientificName.iucn'].str.lower().str.replace(r'\s+','_',regex=True);v=np.log(tr[['AR','WL_N_m2','mass_g_physical']].to_numpy());sd=v.std(0);Z=v/sd;lookup=dict(zip(tr.index,Z));Q=npz['q'];
# Actual three-domain gate failed, only flight-domain rows eligible.
F=read('fd_scenarios.csv');N=read('richness_null.csv');assert set(F.roster)=={'F_only'} and set(F.domain)=={'F'};assert inv.groupby(['study','context']).apply(lambda g:len(g[g.I3&g.A]),include_groups=False).max()==2
# Pair coefficient formula, independent from layer-CWM algebra used in production.
def calc(ss,scenario):
 q=np.array([Q[sc.index(scenario),names.index(s)] for s in ss]);n0=len(ss);pairs=list(itertools.combinations(range(n0),2));dist=np.array([math.dist(lookup[ss[i]],lookup[ss[j]]) for i,j in pairs]);w=q.mean(0);gamma=2*dist.sum()/n0**2;coef=np.array([1-sum(q[i,h]*q[j,h]/w[h] for h in range(len(w)) if w[h]>0) for i,j in pairs]);beta=max(0.,2*float(coef@dist)/n0**2);return np.array([gamma,beta,beta/gamma if gamma>1e-12 else np.nan,float(dist.mean())])
# Exact combinatorial audit, independent loop over each unique subset; all nulls enumerated.
for (study,ctx,scenario),g in F.groupby(['study','context','scenario']):
 t=inv[(inv.study==study)&(inv.context==ctx)&inv.FD2];c=sorted(set(t[t.C].species));a0=sorted(set(t[t.A].species));u=sorted(set(c)|set(a0));base=calc(u,scenario)
 for method,ss in [('union',u),('capture',c),('acoustic',a0)]:
  row=g[g.method==method].iloc[0];v=calc(ss,scenario);eq(v,row[['gamma','beta','fraction','mpd']].to_numpy(float));eq([len(ss),v[1]-base[1],v[2]-base[2]],row[['n','beta_delta','fraction_delta']].to_numpy(float))
  if method=='union':continue
  k=len(ss);comb=list(itertools.combinations(u,k));m=N[(N.study==study)&(N.context==ctx)&(N.scenario==scenario)&(N.method==method)].set_index('metric');assert m.enumerated.all()
  V=np.stack([calc(list(t0),scenario) for t0 in comb])
  for j,key in enumerate(['gamma','beta','fraction','mpd']):
   x=V[:,j];x=x[np.isfinite(x)];r=m.loc[key];eq([v[j],x.mean(),*np.quantile(x,[.025,.975]),(x<=v[j]+1e-12).mean(),len(x),len(comb),len(comb)],[r.observed,r.expected,r.lo,r.hi,r['rank'],r.n_defined,r.n_draws,r.all_combinations])
res={'status':'PASS_INDEPENDENT_ARITHMETIC_NOT_FIELD_CALIBRATION','checks':n,'max_error':err,'fd_rows':len(F),'null_rows':len(N),'source_method':'Independent Poppler layout extraction, dictionaries and explicit pair coefficients; all null subsets re-enumerated.'};(O/'audit.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
