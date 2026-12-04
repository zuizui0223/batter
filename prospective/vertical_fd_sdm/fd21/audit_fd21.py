"""Independent FD21 arithmetic/reconstruction audit, not a new ecological validation.
Reconstruct ridge from panel-centered species rows, not training species pairs.
"""
import hashlib,zipfile,csv,io,json,sys,math,itertools
from pathlib import Path
from collections import defaultdict
import numpy as np
P=Path(__file__).resolve().parent;I=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data');O=P/'results';R=json.loads((O/'receipt.json').read_text());checks=0;maxerr=0.
def eq(x,y):
 global checks
 assert x==y,(x,y);checks+=1
def near(x,y,tol=2e-8):
 global checks,maxerr
 x=np.asarray(x);y=np.asarray(y);eq(x.shape,y.shape);d=float(np.max(np.abs(x-y))) if x.size else 0.;assert d<=tol,d;checks+=x.size;maxerr=max(maxerr,d)
Z={}
for n,sha in R['source_hashes'].items():
 p=I/n;eq(hashlib.sha256(p.read_bytes()).hexdigest(),sha);z=zipfile.ZipFile(p);eq(z.testzip(),None);Z[n]=z
read=lambda z,n,delim=',': list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig')),delimiter=delim))
tr=read(Z['crane-physical-lsa-crosswalk.zip'],'primary_LSA_physical.csv');ac=read(Z['global-acoustic-traits-329.zip'],'candidate_table.csv')
def traits(rows,name,cols):
 keys=['_'.join(r[name].strip().lower().split()) for r in rows];T=np.array([[math.log(float(r[k])) for k in cols] for r in rows]);T=(T-T.mean(0))/T.std(0);return dict(zip(keys,T))
f=traits(tr,'scientificName.iucn',['AR','WL_N_m2','mass_g_physical']);a=traits(ac,'Species',['PF','Band','Call  Dur']);names=sorted(set(f)&set(a));eq(len(names),164);genus=sorted({s.split('_')[0] for s in names});D={s:{} for s in names}
for s in names:
 x,y=f[s],a[s];g=np.array([float(s.split('_')[0]==v) for v in genus]);D[s]={'D0':np.empty(0),'F':x,'A':y,'FA':np.r_[x,y],'B':g,'BF':np.r_[g,x],'BFA':np.r_[g,x,y]}
raw=read(Z['fd21-pinned-forest-input.zip'],'field_match.csv');eq(len(raw),332);bc=read(Z['bat_vertical_fd_FD4.zip'],'vertical_fd_sdm/fd4/b4_rows.tsv','\t');eq(len(bc),72)
S={'acoustic':[r for r in raw if r['method']=='acoustic'],'capture_M1':[r for r in raw if r['method']=='capture'],'capture':bc};EX={'BDFFP','Makiling','Mocoa'}
for key,rows in S.items():
 for r in rows:r['condition']=r.get('condition','pooled');r['low']=int(r['low']);r['high']=int(r['high']);r['total']=r['low']+r['high']
def groups(rows):
 g=defaultdict(list)
 for r in rows:g[(r['forest'],r['condition'])].append(r)
 return g
def admitted(rows,cut,m):
 g=groups([r for r in rows if r['species'] in D and r['forest'] not in EX and r['total']>=cut]);return [r for gg in g.values() if len(gg)>=m and min(sum(r['low'] for r in gg),sum(r['high'] for r in gg))>0 for r in gg]
get=lambda n:list(csv.DictReader((O/n).open()))
coefs=get('coefficients.csv');lookup={};obs={};folds={}
for r in coefs:
 key,setting,forest,model=[r[k] for k in ['source','setting','forest','model']];split,cut,minimum,pen=setting.rsplit('_',3);cut=int(cut[1:]);m=int(minimum[1:]);lam=float(pen[1:]);base=admitted(S[key],cut,m);test=[v for v in base if v['forest']==forest];train=[v for v in base if v['forest']!=forest]
 if split=='cold_genus':
  excluded={v['species'].split('_')[0] for v in test};train=admitted([v for v in train if v['species'].split('_')[0] not in excluded],cut,m)
 eq(len({v['forest'] for v in train}),int(r['donor_forests']));eq(len({v['species'] for v in train}),int(r['donor_taxa']));eq(any(v['forest']==forest for v in train),False)
 ng=groups(train);nF=len({p[0] for p in ng});nP={p:sum(k[0]==p for k in ng) for p in {k[0] for k in ng}};XX=[];yy=[]
 for (fo,cond),rows in ng.items():
  x=np.stack([D[v['species']][model] for v in rows]);y=np.array([math.log((v['high']+.5)/(v['low']+.5)) for v in rows]);w=math.sqrt(2/((len(rows)-1)*nF*nP[fo]));XX.append(w*(x-x.mean(0)));yy.append(w*(y-y.mean()))
 b=np.asarray(json.loads(r['coefficients']));p=len(b);x=np.vstack(XX);y=np.concatenate(yy);c=np.linalg.lstsq(np.vstack([x,np.sqrt(lam)*np.eye(p)]),np.r_[y,np.zeros(p)],rcond=None)[0] if p else np.empty(0);near(b,c,1e-8)
 lookup[(key,setting,forest,model)]=b;folds[(key,setting,forest)]={(v['condition'],v['species']):v for v in test}
print('coefficients verified',len(coefs),flush=True)
def score(n1,n2,h1,h2,d):
 h=h1+h2;n=n1+n2
 if h in (0,n):return 0.
 l=max(0,h-n2);u=min(h,n1)
 # Bisection on the feasible first upper cell using cross-multiplied odds.
 E=math.exp(d)
 for _ in range(90):
  x=(l+u)/2
  if x*(n2-h+x) > E*(n1-x)*(h-x):u=x
  else:l=x
 x=(l+u)/2;pred=[x,n1-x,h-x,n2-h+x];true=[h1,n1-h1,h2,n2-h2];den=[n1,n1,n2,n2]
 return -sum(v*math.log(w/t) for v,w,t in zip(true,pred,den) if v>0)/n
pr=get('pair_predictions.csv');nset=defaultdict(list)
for r in pr:
 key,setting,forest,model=[r[k] for k in ['source','setting','forest','model']];b=lookup[(key,setting,forest,model)];s,t=r['s1'],r['s2'];v,w=[folds[(key,setting,forest)][(r['condition'],u)] for u in [s,t]];yp=math.log((v['high']+.5)/(v['low']+.5))-math.log((w['high']+.5)/(w['low']+.5));dh=float((D[s][model]-D[t][model])@b);near(float(r['observed']),yp);near(float(r['predicted']),dh);near(float(r['squared_error']),(yp-dh)**2);ce=score(v['total'],w['total'],v['high'],w['high'],dh);near(float(r['ce']),ce,2e-8);nset[(key,setting,model,forest,r['condition'])].append((float(r['squared_error']),float(r['ce'])))
print('pair predictions verified',len(pr),flush=True)
forest=defaultdict(list)
for k,v in nset.items():forest[k[:-1]].append(np.mean(v,0))
for r in get('forest_scores.csv'):
 k=tuple(r[x] for x in ['source','setting','model','forest']);near(np.mean(forest[k],0),[float(r['mse']),float(r['ce'])]);eq(len(forest[k])>0,True)
# Recompute beta using explicit between-layer pairwise energy distance, not gamma-alpha.
for r in get('beta_predictions.csv'):
 key,setting,forest,model=[r[k] for k in ['source','setting','forest','model']];d=folds[(key,setting,forest)];rows=[v for (co,s),v in d.items() if co==r['condition']];b=lookup[(key,setting,forest,model)];eta=np.array([D[v['species']][model]@b for v in rows]);q=np.array([(v['high']+.5)/(v['total']+1) for v in rows]);target=q.mean();lo=-80-max(abs(eta));hi=80+max(abs(eta));sig=lambda x:1/(1+np.exp(-x))
 for _ in range(90):
  mid=(lo+hi)/2
  if sig(eta+mid).mean()>target:hi=mid
  else:lo=mid
 pred=sig(eta+(lo+hi)/2);Z0=f if r['domain']=='F' else a;mat=np.array([[np.linalg.norm(Z0[v['species']]-Z0[w['species']]) for w in rows] for v in rows]);gam=mat.mean()
 def beta(x):
  p=x/x.sum();l=(1-x)/(1-x).sum();w=x.mean();return w*(1-w)*sum((2*p[i]*l[j]-p[i]*p[j]-l[i]*l[j])*mat[i,j] for i,j in itertools.product(range(len(x)),repeat=2))/gam
 near(beta(q),float(r['observed']));near(beta(pred),float(r['predicted']));near(abs(beta(q)-beta(pred)),float(r['abs_error']))
result={'status':'PASS_INDEPENDENT_ARITHMETIC_NOT_ECOLOGICAL_VALIDATION','checks':int(checks),'max_numeric_discrepancy':maxerr,'coefficients':len(coefs),'pair_predictions':len(pr),'beta_predictions':len(get('beta_predictions.csv'))};(O/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
