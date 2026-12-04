"""FD22: exact-source overlap and inventory-conditioned FD. No height calibration.
Run python run_fd22.py /mnt/data. Published PDF copies not redistributed.
"""
import hashlib,io,zipfile,json,sys,math,itertools,re,pathlib,collections
import numpy as np,pandas as pd,fitz
from scipy.spatial.distance import cdist
ROOT=pathlib.Path(__file__).resolve().parent; DATA=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path('/mnt/data'); OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
PINS={'fd21-pinned-forest-input.zip':'c3148b7091311d481305d7c6dbc8b120465410926495f2d5ddba84abbda7b878','fd22-public-source-intake.zip':'092b3ceaf4afe235d07749f06a03f44c3e41af99e5179238b5a6ec14e361d2ea','crane-physical-lsa-crosswalk.zip':'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','bat_vertical_fd_FD12.zip':'3224f03463f456023ee7f70a8847579587a65769b7aa5801e05d21b52edb77cf'}
checks=0; maxerr=0.
def ck(a,b,tol=1e-10):
 global checks,maxerr
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape;assert np.array_equal(np.isnan(a),np.isnan(b));sel=np.isfinite(a)&np.isfinite(b);e=float(np.max(np.abs(a[sel]-b[sel]))) if sel.any() else 0.;assert e<=tol,(e,a,b);checks+=a.size;maxerr=max(maxerr,e)
def sha(b):return hashlib.sha256(b).hexdigest()
def zp(n):
 assert sha((DATA/n).read_bytes())==PINS[n],n
 z=zipfile.ZipFile(DATA/n);assert z.testzip() is None;return z
norm=lambda s:re.sub(r'\s+','_',s.strip().lower())
def exact(s):return bool(re.fullmatch('[A-Z][a-z]+ [a-z]+',s)) and not s.startswith('Molossid ')
def words_by_y(page,lo,hi):
 rows=collections.defaultdict(list)
 for w in page.get_text('words'):
  if lo<=w[1]<hi:rows[round(w[1])].append(w)
 return [sorted(ws,key=lambda w:w[0]) for y,ws in sorted(rows.items())]
# Archived cross-method overlap. Nominal effort not calibration.
z=zp('fd21-pinned-forest-input.zip');b=z.read('field_match.csv');assert sha(b)=='389494143fce36ccb1ac04952c544bcbacfea97f904aa744c38df70756d8a9d6';assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='1e51992869f51d50fad44c9f3e2b24d0f07f9e27'
f=pd.read_csv(io.BytesIO(b));assert len(f)==332 and not f.duplicated(['forest','method','species']).any();assert f[['low','high']].ge(0).all().all() and f.effort_ratio.gt(0).all();assert f.groupby(['forest','method']).effort_ratio.nunique().max()==1
cross=[];pair=[];summary=[]
for cut in [1,5,10,20]:
 x=f[f.low+f.high>=cut];j=x[x.method=='capture'].merge(x[x.method=='acoustic'],on=['forest','species'],suffixes=('_c','_a'),validate='one_to_one');expected={(r.forest,r.species) for r in x[x.method=='capture'].itertuples()}&{(r.forest,r.species) for r in x[x.method=='acoustic'].itertuples()};assert expected==set(zip(j.forest,j.species))
 for pc in [.25,.5,1.,0.]:
  h=j.copy() if pc else j[j[['low_c','high_c','low_a','high_a']].gt(0).all(1)].copy()
  h['c']=np.log((h.high_c+pc)/(h.low_c+pc))-np.log(h.effort_ratio_c);h['a']=np.log((h.high_a+pc)/(h.low_a+pc))-np.log(h.effort_ratio_a);h['delta']=h.a-h.c
  for r in h.itertuples():cross.append(dict(cut=cut,pc=pc,forest=r.forest,species=r.species,low_c=r.low_c,high_c=r.high_c,low_a=r.low_a,high_a=r.high_a,c=r.c,a=r.a,delta=r.delta,sign_agree=np.sign(r.c)==np.sign(r.a)))
  ss=[]
  for forest,g in h.groupby('forest'):
   for i,jj in itertools.combinations(list(g.itertuples()),2):
    dc=i.c-jj.c;da=i.a-jj.a;ck(np.array([dc,da]),np.array([math.log((i.high_c+pc)*(jj.low_c+pc)/((i.low_c+pc)*(jj.high_c+pc))),math.log((i.high_a+pc)*(jj.low_a+pc)/((i.low_a+pc)*(jj.high_a+pc)))]));agree=.5 if abs(dc)<1e-12 or abs(da)<1e-12 else float(dc*da>0);ss.append(agree);pair.append(dict(cut=cut,pc=pc,forest=forest,s1=i.species,s2=jj.species,c=dc,a=da,agree=agree))
  summary.append(dict(cut=cut,pc=pc,forests=h.forest.nunique(),matched=len(h),unique_taxa=h.species.nunique(),sign_agree=int((np.sign(h.c)==np.sign(h.a)).sum()),pairs=len(ss),pair_agreement=float(np.mean(ss)) if ss else np.nan))
pd.DataFrame(cross).to_csv(OUT/'archived_overlap.csv',index=False);pd.DataFrame(pair).to_csv(OUT/'archived_pairs.csv',index=False);pd.DataFrame(summary).to_csv(OUT/'archived_summary.csv',index=False)
# PDF source extraction via exact page coordinates, visually verified against rendered pages.
z=zp('fd22-public-source-intake.zip');rec=json.loads(z.read('receipt.json'));rmap={r['name']:r for r in rec};assert len(rec)==3 and rmap['wordley.pdf']['status']=='stop';assert set(z.namelist())=={'appel.pdf','macswiney.pdf','receipt.json'}
for n in ['appel.pdf','macswiney.pdf']:assert sha(z.read(n))==rmap[n]['sha256'] and len(z.read(n))==rmap[n]['bytes']
rows=[];counts=[]
with fitz.open(stream=z.read('appel.pdf'),filetype='pdf') as doc:
 for i,lo,hi in [(5,140,730),(6,95,211)]:
  for ws in words_by_y(doc[i],lo,hi):
   text=[w[4] for w in ws if w[0]<270];g=[w[4] for w in ws if 270<=w[0]<380];c=[w[4] for w in ws if 380<=w[0]<440];a=[w[4] for w in ws if w[0]>=440]
   if not c and not a:continue
   assert len(text)>=2 and g and (len(c) in [0,2]) and (len(a) in [0,2]),ws
   name=' '.join(text[:3] if text[1]=='io/Lasiurus' else text[:2]);n=lambda v:int(v[0].replace(',','')) if v else 0;np0=lambda v:int(v[1].strip('()')) if v else 0
   counts.append(dict(label=name,capture=n(c),acoustic=n(a),cplots=np0(c),aplots=np0(a)))
   rows.append(dict(study='Appel',context='Ducke',forest=True,label=name,species=norm(name) if exact(name) else '',C=bool(c),A=bool(a),guild=' '.join(g)))
c=pd.DataFrame(counts);assert len(c)==60 and c.label.is_unique;ck([(c.capture>0).sum(),(c.acoustic>0).sum(),c.capture.sum(),c.acoustic.sum(),((c.capture>0)&(c.acoustic>0)).sum()],[43,22,454,15375,5]);assert ((c.cplots<=20)&(c.aplots<=20)&(c.cplots<=c.capture)&(c.aplots<=c.acoustic)).all();pd.DataFrame(counts).to_csv(OUT/'appel_margins.csv',index=False)
with fitz.open(stream=z.read('macswiney.pdf'),filetype='pdf') as doc:
 for ws in words_by_y(doc[3],160,635):
  names=[w[4] for w in ws if w[0]<200];v=[]
  for lo,hi in [(200,290),(290,380),(380,470),(470,550)]:
   a=[w[4] for w in ws if lo<=w[0]<hi];assert all(t in ['A','C','C,'] for t in a),a;v.append(('C' in a or 'C,' in a,'A' in a))
  if not any(c or a for c,a in v):continue
  assert len(names)==2,names;name=' '.join(names).strip('*†‡§');
  for context,(c,a) in zip(['CENPAST','PAST','CENFOR','FOR'],v):rows.append(dict(study='MacSwiney',context=context,forest=context in ['CENFOR','FOR'],label=name,species=norm(name) if exact(name) else '',C=c,A=a,guild=''))
d=pd.DataFrame(rows);m=d[d.study=='MacSwiney'];assert m.label.nunique()==37 and len(m)==148
for ctx,cm,am,um in [('CENPAST',17,18,31),('PAST',14,16,26),('CENFOR',17,17,30),('FOR',20,10,26)]:
 g=m[m.context==ctx];ck([g.C.sum(),g.A.sum(),(g.C|g.A).sum()],[cm,am,um])
pooled=m.groupby(['study','label','species'],as_index=False)[['C','A']].any().assign(context='ALL',forest=False,guild='');ck([pooled.C.sum(),pooled.A.sum(),(pooled.C|pooled.A).sum()],[26,19,37]);d=pd.concat([d,pooled],ignore_index=True);d=d[d.C|d.A].copy();d['exact']=d.species.ne('');assert not d.duplicated(['study','context','label']).any()
# Fixed atlas domains and exact support.
z2=zp('bat_vertical_fd_FD2.zip');z12=zp('bat_vertical_fd_FD12.zip');zt=zp('crane-physical-lsa-crosswalk.zip');za=zp('global-acoustic-traits-329.zip');b=z2.read('results/relative_profiles_and_fd.npz');assert sha(b)=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf';npz=np.load(io.BytesIO(b),allow_pickle=False);ns=npz['species'];q=npz['q'];scen=npz['scenario_names'];assert q.shape==(8,245,16);ck(q.sum(2),np.ones(q.shape[:2]));index={s:i for i,s in enumerate(ns)}
t=pd.read_csv(zt.open('primary_LSA_physical.csv'));t['species']=t['scientificName.iucn'].map(norm);t=t.set_index('species');a=pd.read_csv(za.open('candidate_table.csv'));a['species']=a.Species.map(norm);a=a.set_index('species');e=pd.read_csv(z12.open('results/diet_support.csv')).set_index('species');assert len(t)==280 and len(a)==329 and t.index.is_unique and a.index.is_unique and e.index.is_unique
F=np.log(t[['AR','WL_N_m2','mass_g_physical']]);F=(F-F.mean())/F.std(ddof=0);A=np.log(a[['PF','Band','Call  Dur']]);A=(A-A.mean())/A.std(ddof=0);common=[s for s in ns if s in a.index and s in e.index and bool(e.loc[s,'primary'])];assert len(common)==146
T=np.sqrt(e[[c for c in e.columns if c.startswith('Diet-') and c!='Diet-Source']].loc[common].to_numpy(float)/100)/np.sqrt(2);assert T.shape==(146,10);ck((T*T).sum(1),np.full(146,.5));Fs=cdist(F.loc[ns],F.loc[ns]);Df=cdist(F.loc[common],F.loc[common]);Da=cdist(A.loc[common],A.loc[common]);Dt=cdist(T,T);den=[float(v[np.triu_indices(146,1)].mean()) for v in [Df,Da,Dt]];Di=sum(v/x for v,x in zip([Df,Da,Dt],den))/3
original=json.loads(z12.read('results/macro_receipt.json'));ck(den,original['macro']['primary']['distinct_pair_distance_means'])
sets={'F_only':(list(ns),{'F':Fs}),'I3_common':(common,{'F':Df,'A':Da,'T':Dt,'I':Di})}
for k,roster in [('flight280',F.index),('acoustic329',A.index),('traitFA164',F.index.intersection(A.index)),('FD2',ns),('I3',common)]:d[k]=d.species.isin(roster)
d.to_csv(OUT/'inventory.csv',index=False)
support=[];out=[];null=[];rng=np.random.default_rng(20261204)
def metric(D,qq):
 # D n*n; q n*height, equal species mass.
 n=len(qq);p=np.full(n,1/n);P=qq/n;w=P.sum(0);v=np.divide(P,w,where=w>0,out=np.zeros_like(P));g=float(p@D@p);al=float(np.sum(w*np.einsum('ih,ij,jh->h',v,D,v)));beta=max(0.,g-al);ck(g,float(np.sum(D)/n**2));ck(g,al+beta);b2=sum(w[h]*sum(D[i,j]*(p[i]-v[i,h])*(p[j]-v[j,h]) for i in range(n) for j in range(n)) for h in range(len(w)));ck(beta,-b2);return np.array([g,beta,beta/g if g>1e-12 else np.nan,float(D.sum()/(n*(n-1)))])
def batch(D,qq,ix):
 ds=D[ix[:,:,None],ix[:,None,:]];qs=qq[ix];n=ix.shape[1];p=qs/n;w=p.sum(1);v=np.divide(p,w[:,None,:],out=np.zeros_like(p),where=w[:,None,:]>0);g=ds.sum((1,2))/n**2;al=(w*np.einsum('bih,bij,bjh->bh',v,ds,v,optimize=True)).sum(1);b=np.maximum(0,g-al);return np.column_stack([g,b,np.divide(b,g,out=np.full_like(g,np.nan),where=g>1e-12),ds.sum((1,2))/(n*(n-1))])
for (study,ctx),g in d.groupby(['study','context'],sort=True):
 for dom in ['all_labels','exact','flight280','acoustic329','traitFA164','FD2','I3']:
  a0=g if dom=='all_labels' else g[g[dom]];C=set(a0.loc[a0.C,'label']);A0=set(a0.loc[a0.A,'label']);U=C|A0;support.append(dict(study=study,context=ctx,primary=bool(g.forest.iloc[0]),roster=dom,C=len(C),A=len(A0),both=len(C&A0),union=len(U),jaccard=len(C&A0)/len(U) if U else np.nan))
 for roster,(names,distances) in sets.items():
  C=sorted(set(g.loc[g.C,'species'])&set(names));A0=sorted(set(g.loc[g.A,'species'])&set(names));U=sorted(set(C)|set(A0));
  if len(U)<4 or min(len(C),len(A0))<3:continue
  ids=np.array([names.index(s) for s in U]);qi=np.array([index[s] for s in U]);groups={'union':np.arange(len(U)), 'capture':np.array([U.index(s) for s in C]),'acoustic':np.array([U.index(s) for s in A0])};draws={}
  for k in sorted({len(C),len(A0)}):
   comb=math.comb(len(U),k);ix=np.array(list(itertools.combinations(range(len(U)),k))) if comb<=50000 else np.stack([np.sort(rng.choice(len(U),k,replace=False)) for _ in range(1999)]);draws[k]=(ix,comb,comb<=50000)
  for si,sc in enumerate(scen):
   qq=q[si,qi]
   for domain,D in distances.items():
    Du=D[np.ix_(ids,ids)];uu=metric(Du,qq)
    for meth,ii in groups.items():
     vals=metric(Du[np.ix_(ii,ii)],qq[ii]);
     if sc=='P0_reference':ck(vals[1],0.)
     out.append(dict(study=study,context=ctx,primary=bool(g.forest.iloc[0]),roster=roster,domain=domain,scenario=sc,method=meth,n=len(ii),gamma=vals[0],beta=vals[1],fraction=vals[2],mpd=vals[3],beta_delta=vals[1]-uu[1],fraction_delta=vals[2]-uu[2]))
     if meth=='union':continue
     ix,comb,isexact=draws[len(ii)];vv=np.concatenate([batch(Du,qq,ix[b:b+256]) for b in range(0,len(ix),256)]);ck(batch(Du,qq,ii[None,:])[0],vals);ck(batch(Du,qq,ix[:1])[0],metric(Du[np.ix_(ix[0],ix[0])],qq[ix[0]]));
     if isexact:ck(vv[:,3].mean(),uu[3]);
     for t0,v0 in enumerate(['gamma','beta','fraction','mpd']):
      v=vv[:,t0];v=v[np.isfinite(v)];null.append(dict(study=study,context=ctx,primary=bool(g.forest.iloc[0]),roster=roster,domain=domain,scenario=sc,method=meth,n=len(ii),metric=v0,observed=vals[t0],expected=float(v.mean()) if len(v) else np.nan,lo=float(np.quantile(v,.025)) if len(v) else np.nan,hi=float(np.quantile(v,.975)) if len(v) else np.nan,rank=float((v<=vals[t0]+1e-12).mean()) if len(v) and np.isfinite(vals[t0]) else np.nan,n_draws=len(ix),n_defined=len(v),all_combinations=comb,enumerated=isexact))
S=pd.DataFrame(support);S.to_csv(OUT/'inventory_support.csv',index=False);M=pd.DataFrame(out);M.to_csv(OUT/'fd_scenarios.csv',index=False);N=pd.DataFrame(null);N.to_csv(OUT/'richness_null.csv',index=False)
print('ARCHIVE',pd.DataFrame(summary).query('pc==0.5').to_string(index=False));print('SUPPORT',S.query("roster in ['all_labels','exact','FD2','I3']").to_string(index=False));print('PRIMARY FD',M.query("primary and scenario=='P3_reference' and (domain=='I' or roster=='F_only')")[['study','context','roster','method','n','gamma','beta','fraction']].to_string(index=False));print('NULL',N.query("primary and scenario=='P3_reference' and (domain=='I' or roster=='F_only') and metric in ['beta','fraction']")[['study','context','roster','method','metric','observed','expected','rank','n_draws']].to_string(index=False))
receipt={'status':'CROSS_METHOD_HEIGHT_ADMISSION_STOP_INVENTORY_SCENARIO_ONLY','protocol':'016157053bb0769eafac0a5a06aca66ad37cb7af','pins':PINS,'source_receipt':rec,'checks':checks,'max_error':maxerr,'counts':{'archived_rows':332,'inventory_rows':len(d),'support_rows':len(S),'fd_rows':len(M),'null_rows':len(N),'source_studies':2,'common_domain_roster':146},'domain_normalizers':den,'height_calibration_gate':False,'limitations':['Original PDFs verified and visually inspected; no paired per-height capture/acoustic records admitted.','Published inventory positive labels conditional on study protocols; not ecological absences.','No synonym or sonotype assignment.','All projected FD uses fixed FD2 q, not observed height.','Uniform subsets describe richness effects, not ecological null of detection.','Wordley publisher PDF denied HTTP403; ambiguous table not used.']};(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print('CHECKS',checks,maxerr)
