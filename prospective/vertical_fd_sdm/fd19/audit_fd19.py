"""Independent direct Rao sums, coordinate counts, and certificate replay. No field validation."""
import csv, json, zipfile, hashlib, math, itertools, statistics, sys
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from scipy.stats import binom
import numpy as np
P=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data');R=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent/'results'
rec=json.loads((R/'receipt.json').read_text());z=zipfile.ZipFile(P/'fd18-source-intake.zip');tracks=defaultdict(list);meta={}
for row in csv.DictReader(z.read('solar.csv').decode('utf-8-sig').splitlines(),delimiter=';'):
 id=row['Trajectory_identifier'];v=tuple(float(row[k].replace(',','.')) for k in ['-dz (m)','z (m)','+dz (m)']);tracks[id].append(v);m=(row['id_site'],row['guild'],row['Species_corrected']);assert id not in meta or meta[id]==m;meta[id]=m
assert len(tracks)==1319 and sum(map(len,tracks.values()))==15346
T=defaultdict(list)
for id,h in tracks.items():T[meta[id][0]].append((len(h),meta[id][1],meta[id][2],*[statistics.median(v[j] for v in h) for j in range(3)]))
settings={'primary':(3,5,5),'z2':(3,5,2),'z10':(3,5,10),'points1':(1,5,5),'points5':(5,5,5),'tracks3':(3,3,5),'tracks10':(3,10,5)}
checks=0;errmax=0.
def ck(x,y,tol=1e-9):
 global checks,errmax
 e=abs(float(x)-float(y));assert e<=tol,(x,y,e);checks+=1;errmax=max(errmax,e)
def getrows(file):return list(csv.DictReader((R/file).open()))
@lru_cache(None)
def cp_inv(k,n,p,side):
 # independent bisection of binomial tail (monotone in the candidate proportion)
 if (side=='L' and k==0) or (side=='U' and k==n):return float(side=='U')
 a,b=0.,1.
 for _ in range(55):
  m=(a+b)/2
  if side=='L':
   if binom.sf(k-1,n,m)<p:a=m
   else:b=m
  else:
   if binom.cdf(k,n,m)>p:a=m
   else:b=m
 return (a+b)/2
def interval(k0,k1,n,K,mode,nt):
 l,u=k0/n,k1/n
 if mode=='nominal_count':l=cp_inv(k0,n,.05/(2*nt),'L');u=cp_inv(k1,n,.05/(2*nt),'U')
 return l/(K+(1-K)*l),K*u/(1+(K-1)*u)
@lru_cache(None)
def group(setting,site,lab,kind):
 mp,mt,h=settings[setting];rows=[r for r in T[site] if r[0]>=mp and r[1 if kind=='guild' else 2]==lab];n=len(rows);assert n>=mt
 return [sum(r[j]>h for r in rows) for j in [3,4,5]],n,rows
@lru_cache(None)
def auc(a,b,x,y):return sum(1 if r[x]>s[y] else .5 if r[x]==s[y] else 0 for r in a for s in b)/(len(a)*len(b))
for r in getrows('guild_site_bounds.csv'):
 a,b=r['pair'].split('-');ca,na,ta=group(r['setting'],r['site'],a,'guild');cb,nb,tb=group(r['setting'],r['site'],b,'guild');K=float(r['K']);mode=r['mode'];L,U=interval(ca[0],ca[2],na,K,mode,2);l,u=interval(cb[0],cb[2],nb,K,mode,2)
 for key,val in [('n1',na),('n2',nb),('point_diff',ca[1]/na-cb[1]/nb),('lower',L-u),('upper',U-l),('auc',auc(tuple(ta),tuple(tb),4,4)),('auc_lo',auc(tuple(ta),tuple(tb),3,5)),('auc_hi',auc(tuple(ta),tuple(tb),5,3))]:ck(r[key],val)
 assert (r['robust_positive']=='True')==(L-u>1e-12) and (r['robust_negative']=='True')==(U-l< -1e-12)
# Independent parsing and population standardization of original trait sources.
def trait(file,member,name,cols,log=True):
 zs=zipfile.ZipFile(P/file);rows=list(csv.DictReader(zs.read(member).decode('utf-8-sig').splitlines()));raw={ '_'.join(r[name].strip().lower().split()):[math.log(float(r[c])) if log else float(r[c]) for c in cols] for r in rows};assert len(raw)==len(rows)
 if log:
  a=list(zip(*raw.values()));mu=[statistics.mean(v) for v in a];sd=[statistics.pstdev(v) for v in a];raw={k:[(v[j]-mu[j])/sd[j] for j in range(len(v))] for k,v in raw.items()}
 return raw
F=trait('crane-physical-lsa-crosswalk.zip','primary_LSA_physical.csv','scientificName.iucn',['AR','WL_N_m2','mass_g_physical']);A=trait('global-acoustic-traits-329.zip','candidate_table.csv','Species',['PF','Band','Call  Dur']);Z=zipfile.ZipFile(P/'bat_vertical_fd_FD12.zip');D={r['species']:[math.sqrt(float(r['Diet-'+k])/100/2) for k in ['Inv','Vend','Vect','Vfish','Vunk','Scav','Fruit','Nect','Seed','PlantO']] for r in csv.DictReader(Z.read('results/diet_support.csv').decode().splitlines()) if r['valid']=='True'}
means=json.loads(Z.read('results/macro_receipt.json'))['macro']['primary']['distinct_pair_distance_means'];mapinv={v:k for k,v in rec['matched_names'].items()}
@lru_cache(None)
def dist(names,dom):
 def d(x,y,dom):
  if dom=='I2':return (d(x,y,'F')/means[0]+d(x,y,'A')/means[1])/2
  s={'F':F,'A':A,'T':D}[dom];return math.dist(s[x],s[y])
 return [[d(a,b,dom) for b in names] for a in names]
def value(q,d):
 n=len(q);g=sum(map(sum,d))/n**2;alpha=0.
 for v in [q,[1-x for x in q]]:
  s=sum(v)
  if s:alpha+=sum(v[i]*v[j]*d[i][j] for i in range(n) for j in range(n))/(n*s)
 return g-alpha
for r in getrows('trait_fd_site_bounds.csv'):
 names=tuple(r['species'].split(';'));n=len(names);d=dist(names,r['domain']);K=float(r['K']);gamma=sum(map(sum,d))/n**2;lo=[];hi=[];point=[];tracks=0
 for name in names:
  c,m,_=group(r['setting'],r['site'],mapinv[name],'species');l,u=interval(c[0],c[2],m,K,r['mode'],n);lo.append(l);hi.append(u);point.append(c[1]/m);tracks+=m
 for k,v in [('n',n),('tracks',tracks),('gamma',gamma),('point_beta',value(point,d))]:ck(r[k],v)
 for k,v in [('box_l',lo),('box_u',hi)]:
  for x,y in zip(json.loads(r[k]),v):ck(x,y)
 mn,mx=json.loads(r['min_q']),json.loads(r['max_q']);assert all(l-1e-10<=x<=u+1e-10 for vec in [mn,mx] for l,u,x in zip(lo,hi,vec))
 vmin=value(mn,d);vmax=max(value(v,d) for v in itertools.product(*zip(lo,hi)));ck(r['upper_beta'],vmax);ck(value(mx,d),vmax);ck(r['feasible_min_beta'],vmin)
 # Gradient from direct within-layer Rao terms (not centered matrix formula).
 if sum(mn)>1e-12 and sum(mn)<n-1e-12:
  grad=np.zeros(n)
  for sign,v in [(-1,mn),(1,[1-x for x in mn])]:
   s=sum(v);dv=[sum(d[i][j]*v[j] for j in range(n)) for i in range(n)];vdv=sum(x*y for x,y in zip(v,dv));grad+=sign*(2*np.array(dv)/s-vdv/s**2)/n
  cert=max(0.,vmin+sum(g*((l if g>=0 else u)-x) for g,l,u,x in zip(grad,lo,hi,mn))-1e-12)
 else:cert=0.
 ck(r['lower_beta'],cert);ck(float(r['optimality_gap']),float(r['feasible_min_beta'])-float(r['lower_beta']));assert float(r['optimality_gap'])<1e-7
 if gamma>1e-12:
  for k in ['point','lower','upper']:ck(r[k+'_fraction'],float(r[k+'_beta'])/gamma)
 else:assert not r['point_fraction'] and not r['lower_fraction'] and not r['upper_fraction']
# Independently recompute arithmetic summary tables.
for detail,summary,keys,cols in [('guild_site_bounds.csv','guild_summary.csv',['setting','pair','mode','K'],{'point_diff':'point_diff','lower':'lower','upper':'upper','auc':'auc','auc_lo':'auc_lo','auc_hi':'auc_hi'}),('trait_fd_site_bounds.csv','trait_fd_summary.csv',['setting','domain','mode','K'],{'point':'point_fraction','lower':'lower_fraction','upper':'upper_fraction'})]:
 groups=defaultdict(list)
 for r in getrows(detail):groups[tuple(r[k] for k in keys)].append(r)
 for r in getrows(summary):
  g=groups[tuple(r[k] for k in keys)];ck(r['sites'],len({v['site'] for v in g}))
  for k,col in cols.items():
   v=[float(x[col]) for x in g if x[col]!=''];ck(r[k],statistics.mean(v)) if v else None
   if not v:assert not r[k]
  if detail.startswith('guild'):
   ck(r['positive'],sum(x['robust_positive']=='True' for x in g));ck(r['negative'],sum(x['robust_negative']=='True' for x in g))
  else:ck(r['defined'],sum(x['point_fraction']!='' for x in g));ck(r['gap'],max(float(x['optimality_gap']) for x in g))
result={'status':'PASS_DIRECT_ARITHMETIC_AND_CERTIFICATE_REPLAY_NOT_FIELD_VALIDATION','checks':checks,'max_abs_difference':errmax,'guild_rows':len(getrows('guild_site_bounds.csv')),'fd_rows':len(getrows('trait_fd_site_bounds.csv'))};(R/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
