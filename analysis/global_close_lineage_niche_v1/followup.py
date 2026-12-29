from common import *
import re, zipfile
# POST HOC: prior result suggested geography/selection and fixed-tree sensitivity.
# geography: exact same 35 (or whatever observed) species, group FE before vs after realm.
R=[];C=[];Dout=[]
q0=groups(Q[Q.realm.notna()],'gg_realm')
q1=groups(Q,'gg')
def calc(q,g,Y,cov=None,base=None,perm=False):
 base=base or ['mass'];Z=np.column_stack([pd.get_dummies(q[g],dtype=float),z(q[base])]);X=z(q[T])
 if cov is not None:
  L=cholesky(cov+1e-10*np.eye(len(q)),lower=True)
  Z=solve_triangular(L,Z,lower=True);X=solve_triangular(L,X,lower=True);Y=solve_triangular(L,Y,lower=True)
 a,b=fit(Z,X,Y,min_df=8,cluster=q.genus.to_numpy(),perm=perm)
 return a,b
for name,q,g in [('full_genus',q1,'gg'),('same_realm_subset_genus',q0,'gg'),('same_realm_subset_genus_realm',q0,'gg_realm')]:
 for method,ca in [('FE',None),('PGLS0.9',ksub(q.index,.9))]:
  for domain,cols in [('climate_center',CL),('climate_width',CW)]+[(x,[x]) for x in CL]:
   a,b=calc(q,g,z(q[cols]),ca,perm=ca is None)
   meta=dict(scenario=name,method=method,domain=domain,**cohort_summary(q),groups=q[g].nunique())
   R.append(dict(meta,**a))
   if b is not None:
    for i,t in enumerate(T):
     for j,c in enumerate(cols):C.append(dict(meta,trait=t,response=c,beta=b[i,j]))
pd.DataFrame(R).to_csv(OUT/'geography_models.csv',index=False)
pd.DataFrame(C).to_csv(OUT/'geography_coefficients.csv',index=False)
# Same-source study/rounded-coordinate food comparison support. No pseudo replication.
f=pd.read_csv(FINE/'outputs/pairs.csv.gz')
for (dom,r,gate),v in f.groupby(['domain','resolution','site_gate']):
 q=Q[Q.guild.eq('invertebrate' if dom=='arthropod' else 'fruit')]
 h=v[v.a.isin(q.index)&v.b.isin(q.index)&v.congeneric].copy()
 h=h[[q.loc[a,'gg']==q.loc[b,'gg'] for a,b in zip(h.a,h.b)]]
 Dout.append(dict(domain=dom,resolution=r,site_gate=gate,pair_study_cases=len(h),distinct_pairs=h[['a','b']].drop_duplicates().shape[0] if len(h) else 0,studies=h.study.nunique(),species=len(set(h.a)|set(h.b))))
pd.DataFrame(Dout).to_csv(OUT/'same_study_overlap.csv',index=False)
# 20 evenly spaced draws (pre-specified index k=0,50,...,950 if 1000 trees).
# Verify first tree exact against parent covariance; no new taxonomic matching. 
full=Q
ix={v:i for i,v in enumerate(full.phylacine_name)}
assert len(ix)==len(full)
f=zipfile.ZipFile(BASE/'inputs/PHYLACINE_1.2.1.zip').open('Data/Phylogenies/Complete_phylogeny.nex')
translate={};started=False;trees=0;data=[];tree_checks=[]
# only 98 species from each tree path matrix, not full 5831 covariance
def corparse(tree):
 tokens=re.findall(r'[^\s(),:;]+|[(),:;]',tree);pos=0;cov=np.zeros((len(ix),len(ix)))
 def parse():
  nonlocal pos
  if tokens[pos]=='(':
   pos+=1;ch=[parse()]
   while tokens[pos]==',':pos+=1;ch.append(parse())
   assert tokens[pos]==')';pos+=1
   if tokens[pos] not in [':',',',')',';']:pos+=1
   tips=np.concatenate(ch) if ch else np.array([],dtype=int)
  else:
   nm=translate.get(tokens[pos],tokens[pos]);pos+=1
   tips=np.array([ix[nm]],int) if nm in ix else np.array([],int)
  length=0.
  if tokens[pos]==':':pos+=1;length=float(tokens[pos]);pos+=1
  if len(tips):cov[np.ix_(tips,tips)]+=length
  return tips
 tips=parse();assert tokens[pos]==';' and len(tips)==len(ix) and (cov.diagonal()>0).all()
 d=np.sqrt(cov.diagonal());return cov/d[:,None]/d[None,:]
fine=groups(Q[Q.guild.eq('invertebrate')].join(PCs['batbase_arthropod_order'],how='inner'),'gg')
for line in f:
 l=line.decode().strip()
 if l.upper().startswith('TRANSLATE'):started=True;continue
 if started:
  if l==';':started=False;continue
  m=re.fullmatch(r'(\d+)\s+([^,;]+)[,;]?',l)
  if m:translate[m[1]]=m[2].strip()
 if not l.upper().startswith('TREE '):continue
 i=trees;trees+=1
 if i%50!=0 or i>=1000:continue
 cor=corparse(l[l.index('('):])
 if i==0:
  err=float(np.max(np.abs(cor-ksub(full.index,1))));assert err<1e-9
  tree_checks.append(dict(tree_index=i,max_abs_error_parent=err))
 for name,q,g,domain,base,Y,labels in [
   ('full_genus',q1,'gg','climate_center',['mass'],z(q1[CL]),CL),
   ('full_genus',q1,'gg','climate_width',['mass'],z(q1[CW]),CW),
   ('same_realm_subset_genus_realm',q0,'gg_realm','climate_center',['mass'],z(q0[CL]),CL),
   ('fine_arthropod',fine,'gg','climate_center',['mass']+FPC,z(fine[CL]),CL),
   ('fine_arthropod',fine,'gg','food',['mass']+CL,P['batbase_arthropod_order'].loc[fine.index].to_numpy(),P['batbase_arthropod_order'].columns)]:
  ji=full.index.get_indexer(q.index);assert min(ji)>=0
  for lam in [.5,.9,1.]:
   V=(1-lam)*np.eye(len(q))+lam*cor[np.ix_(ji,ji)]
   a,b=calc(q,g,Y,V,base)
   row=dict(tree_index=i,scenario=name,domain=domain,lambda_=lam,**cohort_summary(q),groups=q[g].nunique(),**a)
   if b is not None and domain=='climate_center':
    row.update({f'beta_{t}_{c}':b[j,k] for j,t in enumerate(T) for k,c in enumerate(labels)})
   data.append(row)
assert trees>=951,trees
pd.DataFrame(data).to_csv(OUT/'tree_sensitivity.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(tree_checks).assign(total_trees=trees,sampled_trees=len(set(x['tree_index'] for x in data))).to_csv(OUT/'tree_checks.csv',index=False)
print('trees',trees,'draws',len(set(x['tree_index'] for x in data)),'fits',len(data))
print(pd.DataFrame(R).query("domain=='climate_center'")[['scenario','method','species','groups','adjusted_all','partial_DIII','partial_DV','partial_peak']].to_string(index=False))
print(pd.DataFrame(data).query("lambda_==0.9").groupby(['scenario','domain'])[['adjusted_all','partial_DIII','partial_DV','partial_peak']].agg(['min','median','max']).round(3).to_string())
