from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent; R=O.parents[1]; D=R/'database/tables';F=['finger','peak','band','mass']
def read(f):return pd.read_csv(D/(f+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key');S=read('species').set_index('accepted_key');B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
U=pd.DataFrame({'finger':T.digit3_over_digit5.where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])),'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda x:x>0)
for v in pd.read_csv(R/'analysis/trait_completion_v1/trait_overlay.csv').query("tier=='direct' and status=='filled'").itertuples():
 if v.key in U.index and pd.isna(U.loc[v.key,v.trait]):U.loc[v.key,v.trait]=v.value
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
s=pd.read_csv(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0);U=(np.log(U)-s.mean_log)/s.sd_log
U=U.join(S[['family','genus']]).join(T.foraging_group).rename(columns={'foraging_group':'guild'})
A=read('forest_species');A=A[~A.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~A.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012',na=False)&A.value_kind.str.startswith('share')&A.method.isin(['capture','acoustic'])]
a=A.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&(a.n>=10)].copy();a['block']=a.method+'|'+a.forest+'|'+a.panel
d=pd.read_csv(R/'analysis/niche_three_traits_v1/multilayer_profiles.csv').drop(columns=F+['family','genus'])
def spread(r):
 n=np.array(json.loads(r.counts));e=np.array(json.loads(r.efforts));p=n/e;p/=p.sum();L=len(p);z=np.linspace(0,1,L);mu=p@z;v=p@((z-mu)**2);j=min(int(np.floor(mu*(L-1)+1e-12)),L-2);vmin=max(0,(mu-z[j])*(z[j+1]-mu));den=mu*(1-mu)-vmin
 return np.clip((v-vmin)/den,0,1) if den>1e-9 else np.nan
d['spread']=[spread(r) for r in d.itertuples()]
a=a.join(U,on='key').dropna(subset=['guild']);d=d.join(U,on='key').dropna(subset=['guild'])
from scipy.linalg import helmert,cho_factor,cho_solve,null_space
from scipy.optimize import minimize
# Full canonical shared-history correlation matrix. Repair tiny non-PSD component.
r=read('relatedness');names=sorted(set(r.species_a)|set(r.species_b));ix={k:i for i,k in enumerate(names)}
K0=np.eye(len(names));i=r.species_a.map(ix);j=r.species_b.map(ix)
assert len(r)==len(names)*(len(names)-1)//2 and not r[['species_a','species_b']].duplicated().any()
K0[i,j]=K0[j,i]=r.shared_history
eig,V=np.linalg.eigh(K0);K=(V*np.maximum(eig,1e-6))@V.T;sd=np.sqrt(K.diagonal());K/=sd[:,None]*sd[None,:]
phy=np.load(R/'analysis/voice_bone_v1/inputs/phylogeny_mean20.npz');pn=list(phy['names']);pk=phy['K'];pi={k:i for i,k in enumerate(pn)}
aliases=[]
for v in pd.read_csv(R/'analysis/new_sources_v1/inputs/keys.csv').itertuples():
 if v.taxon_key in pi and v.accepted_key not in pi:pi[v.accepted_key]=pi[v.taxon_key]
 if v.taxon_key in ix and v.accepted_key not in ix:
  ix[v.accepted_key]=ix[v.taxon_key];aliases.append(dict(tree_key=v.taxon_key,accepted_key=v.accepted_key))
pd.DataFrame(aliases).to_csv(O/'full_tree_aliases.csv',index=False)
pd.DataFrame([dict(taxa=len(names),min_eig_before=eig.min(),negative_eigenvalues=(eig<0).sum(),max_abs_change=np.abs(K-K0).max(),rms_change=np.sqrt(np.mean((K-K0)**2)),min_eig_after=np.linalg.eigvalsh(K).min(),sensitivity_taxa=len(pn))]).to_csv(O/'phylo_audit.csv',index=False)
# PCA is a description of the full directly measured, reviewed-guild roster, not a fitted outcome model.
G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
P=U[U.guild.isin(G)].dropna(subset=F[:3]).copy()
Z=P[F[:3]].to_numpy();mu=Z.mean(0);_,sv,Vt=np.linalg.svd(Z-mu,full_matrices=False)
for j in range(3):
 if Vt[j,np.abs(Vt[j]).argmax()]<0:Vt[j]*=-1
PC=['PC1','PC2','PC3'];P[PC]=(Z-mu)@Vt.T
P.reset_index().to_csv(O/'trait_space.csv',index=False)
pd.DataFrame(Vt,index=PC,columns=F[:3]).assign(explained_variance=sv**2/(sv**2).sum()).to_csv(O/'pca_loadings.csv')
pd.DataFrame({'mean_frozen':mu},index=F[:3]).to_csv(O/'pca_center.csv')
a=a.join(P[PC],on='key');d=d[d.method.isin(['capture','acoustic'])].join(P[PC],on='key')
food=pd.read_csv(R/'analysis/congeneric_diet_niche_v1/pairs.csv.gz')
food=food.set_index(['method','block','pair']).same_food.to_dict()
# Build pairs from original observation profiles, rather than reuse prior outcome model.
def pairs(h,lab):
 rows=[]
 for block,g in h.groupby('block'):
  assert not g.key.duplicated().any(),block
  for x,y in itertools.combinations(g.sort_values('key').itertuples(),2):
   if x.guild!=y.guild or x.family!=y.family or x.guild not in G:continue
   if not np.isfinite([getattr(x,c) for c in F]+[getattr(y,c) for c in F]).all():continue
   if x.key not in ix or y.key not in ix or ix[x.key]==ix[y.key]:continue
   p=x.key+'|'+y.key;z=np.array([getattr(x,c)-getattr(y,c) for c in F[:3]]);pc=np.array([getattr(x,c)-getattr(y,c) for c in PC])
   assert np.isclose(np.linalg.norm(z),np.linalg.norm(pc))
   v=dict(sample=lab,method=x.method,forest=x.forest,block=block,group=block+'|'+x.guild+'|'+x.family,guild=x.guild,family=x.family,pair=p,a=x.key,b=y.key,congeneric=x.genus==y.genus,genus_a=x.genus,genus_b=y.genus,shared_food=bool(food.get((x.method,block,p),False)) if lab=='binary' else False,center_gap=abs(x.center-y.center),fdist=np.linalg.norm(z)/np.sqrt(3),axis1=abs(pc[0]),axis23=np.linalg.norm(pc[1:]),massgap=abs(x.mass-y.mass),massmean=(x.mass+y.mass)/2,phylo=1-K[ix[x.key],ix[y.key]],phylo_mean20=1-pk[pi[x.key],pi[y.key]] if x.key in pi and y.key in pi and pi[x.key]!=pi[y.key] else np.nan,**{c+'_gap':abs(v) for c,v in zip(F[:3],z)})
   if lab!='binary':
    # Same native source/panel and same layer geometry; compare effort-normalized distributions.
    if x.L!=y.L:continue
    q=np.array(json.loads(x.counts))/np.array(json.loads(x.efforts));r=np.array(json.loads(y.counts))/np.array(json.loads(y.efforts));q/=q.sum();r/=r.sum()
    v['width_gap']=abs(x.width-y.width);v['hellinger']=np.linalg.norm(np.sqrt(q)-np.sqrt(r))/np.sqrt(2)
   rows.append(v)
 return pd.DataFrame(rows)
known=['db_effort','simultaneous_equal_design','published_effort']
frames=[pairs(a,'binary'),pairs(d,'native_all'),pairs(d[d.basis.isin(known)],'native_effort')]
D=pd.concat(frames,ignore_index=True);D.to_csv(O/'pairs.csv',index=False)
base=['fdist','massgap','massmean','phylo'];axes=['axis1','axis23','massgap','massmean','phylo']
cov=[];eff=[];gls=[];audit=[]
def prune(h,terms,y):
 q=h.dropna(subset=terms+[y]).copy()
 if len(q):q=q[q.groupby('group').pair.transform('nunique')>=2]
 return q.reset_index(drop=True)
def fit(q,terms,y,weight):
 if len(q)==0:return None
 # Orthogonal projection of weighted group means (groups nested in forests).
 X=q[terms+[y]].to_numpy();g=pd.factorize(q.group)[0];w=1/q.groupby('forest' if weight=='forest' else 'pair').pair.transform('size').to_numpy(float)
 n=g.max()+1
 if len(q)-n-len(terms)<4:return None
 den=np.bincount(g,weights=w);means=np.stack([np.bincount(g,weights=w*X[:,j])/den for j in range(X.shape[1])],axis=1)
 X=(X-means[g])*np.sqrt(w[:,None]);x=X[:,:-1];v=X[:,-1]
 if np.linalg.matrix_rank(x,tol=1e-9)<len(terms):return None
 return np.linalg.lstsq(x,v,rcond=None)[0]
def stats(h,lab,m,scope,guild,y,spec,terms,weight='forest',primary=False):
 q=prune(h,terms,y);sp=sorted(set(q.a)|set(q.b));nf=q.forest.nunique();npair=q.pair.nunique();ng=q.group.nunique()
 row=dict(sample=lab,method=m,scope=scope,guild=guild,outcome=y,spec=spec,weight=weight,primary=primary,rows=len(q),forests=nf,species=len(sp),pairs=npair,groups=ng,fit=False,complete_deletions=False)
 cov.append(row)
 if nf<3 or len(sp)<10 or npair<10:return q,None
 b=fit(q,terms,y,weight)
 if b is None:return q,None
 row['fit']=True;e=[];rng=[]
 for axis,units in [('forest',q.forest.unique()),('species',sp),('pair',q.pair.unique())]:
  vs=[]
  for k in units:
   r=q[(q.a!=k)&(q.b!=k)] if axis=='species' else q[q[axis]!=k]
   r=prune(r,terms,y);v=fit(r,terms,y,weight)
   if v is not None:vs.append(v)
  if len(vs)==len(units) and len(vs)>=3:
   z=np.array(vs);e.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)));rng.append([z.min(0),z.max(0)])
  else:e.append(np.full(len(terms),np.nan));rng.append([np.full(len(terms),np.nan)]*2)
 row['complete_deletions']=bool(np.isfinite(e).all());se=np.maximum.reduce(e);df=min(nf,len(sp),npair)-1
 for j,k in enumerate(terms):
  ci=t.ppf(.975,df)*se[j];p=2*t.sf(abs(b[j]/se[j]),df) if se[j]>0 and np.isfinite(se[j]) else np.nan
  eff.append(dict(**row,term=k,beta=b[j],lo=b[j]-ci,hi=b[j]+ci,p=p,se_forest=e[0][j],se_species=e[1][j],se_pair=e[2][j],forest_delete_min=rng[0][0][j],forest_delete_max=rng[0][1][j],species_delete_min=rng[1][0][j],species_delete_max=rng[1][1][j],pair_delete_min=rng[2][0][j],pair_delete_max=rng[2][1][j]))
 return q,b
def mixed(q,lab,m,scope,y):
 # Unordered-endpoint multiple membership and repeat-dyad covariance.
 keys=sorted(set(q.a)|set(q.b));ii=[ix[k] for k in keys]
 if len(ii)!=len(set(ii)):return
 L={k:j for j,k in enumerate(keys)};Z=np.zeros((len(q),len(keys)));r=np.arange(len(q));Z[r,q.a.map(L)]=Z[r,q.b.map(L)]=1/np.sqrt(2)
 W=pd.get_dummies(q.pair,dtype=float).values;X=q[base].to_numpy();Y=q[y].to_numpy()
 xx=[];yy=[];zz=[];ww=[]
 for ids in q.groupby('group').indices.values():
  H=helmert(len(ids),full=False);xx.append(H@X[ids]);yy.append(H@Y[ids]);zz.append(H@Z[ids]);ww.append(H@W[ids])
 X=np.vstack(xx);Y=np.concatenate(yy);Z=np.vstack(zz);W=np.vstack(ww)
 H=np.array([Z@Z.T,Z@K[np.ix_(ii,ii)]@Z.T,W@W.T]);Q=null_space(X.T);r=Q.T@Y;GG=np.array([Q.T@h@Q for h in H]);I=np.eye(len(r))
 def obj(z):
  try:
   C=cho_factor(I+np.tensordot(np.expm1(z),GG,axes=1),check_finite=False)
   return 2*np.log(np.diag(C[0])).sum()+len(r)*np.log(max(r@cho_solve(C,r,check_finite=False)/len(r),1e-15))
  except (ValueError,np.linalg.LinAlgError):return 1e100
 opts=[minimize(obj,np.full(3,v),bounds=[(0,np.log1p(1e4))]*3,method='L-BFGS-B',options={'maxiter':200,'ftol':1e-10}) for v in [0.,.25,2.]]
 ok=[o for o in opts if o.success and np.isfinite(o.fun)];o=min(ok or opts,key=lambda v:v.fun);rr=np.expm1(o.x)
 C=cho_factor(np.eye(len(Y))+np.tensordot(rr,H,axes=1),check_finite=False);W=cho_solve(C,X,check_finite=False);inv=np.linalg.inv(X.T@W);b=inv@W.T@Y;e=Y-X@b;s=e@cho_solve(C,e,check_finite=False)/(len(Y)-len(base));se=np.sqrt(np.diag(inv)*s);df=min(q.forest.nunique(),len(keys),q.pair.nunique())-1
 for j,k in enumerate(base):
  ci=t.ppf(.975,df)*se[j];gls.append(dict(sample=lab,method=m,scope=scope,outcome=y,term=k,rows=len(q),forests=q.forest.nunique(),species=len(keys),pairs=q.pair.nunique(),beta=b[j],lo=b[j]-ci,hi=b[j]+ci,converged=bool(ok),iid_species_ratio=rr[0],phylo_species_ratio=rr[1],dyad_ratio=rr[2]))
for lab in ['binary','native_effort','native_all']:
 for m in ['capture','acoustic']:
  h=D[(D['sample']==lab)&(D.method==m)]
  for scope in ['family','genus']:
   q=h if scope=='family' else h[h.congeneric]
   for y in (['center_gap'] if lab=='binary' else ['center_gap','width_gap','hellinger']):
    qfit,b=stats(q,lab,m,scope,'pooled',y,'joint_distance',base,primary=(lab=='binary'))
    if lab=='binary' and b is not None:
     mixed(qfit,lab,m,scope,y)
     stats(q,lab,m,scope,'pooled',y,'axis_decomposition',axes)
     stats(q,lab,m,scope,'pooled',y,'joint_equal_pair',base,'pair')
     stats(q,lab,m,scope,'pooled',y,'mean20_distance',['fdist','massgap','massmean','phylo_mean20'])
    for g in G:
     stats(q[q.guild==g],lab,m,scope,g,y,'joint_distance',base)
    if lab=='binary':
     stats(q[q.shared_food],lab,m,scope,'shared_food',y,'joint_distance',base)
     # dyad-averaged association: not within-survey panel comparison.
     cols=['fdist','massgap','massmean','phylo','center_gap']
     if len(q):
      z=q.groupby(['pair','a','b','guild','family'],as_index=False)[cols].mean()
      z['group']=z.guild+'|'+z.family
      # No artificial forest ID: diagnostic equal dyad OLS with species/dyad jackknife only.
      zz=z[z.groupby('group').pair.transform('nunique')>=2].copy()
      if len(zz):
       zz['forest']='dyad_average'
       bb=fit(zz,base,'center_gap','pair')
       if bb is not None:
        for j,k in enumerate(base):audit.append(dict(method=m,scope=scope,term=k,dyads=len(zz),species=len(set(zz.a)|set(zz.b)),beta=bb[j]))
    print(lab,m,scope,y,flush=True)
C=pd.DataFrame(cov);E=pd.DataFrame(eff);E['p_holm']=np.nan
sel=E.primary&E.term.eq('fdist')&E.p.notna()
p=E.loc[sel,'p'].sort_values();E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(4,4-len(p),-1)))
C.to_csv(O/'coverage.csv',index=False);E.to_csv(O/'effects.csv',index=False);pd.DataFrame(gls).to_csv(O/'dyadic_phylo_sensitivity.csv',index=False);pd.DataFrame(audit).to_csv(O/'dyad_average_sensitivity.csv',index=False)
print('PCA',len(P),P.guild.value_counts().to_dict());print(pd.read_csv(O/'pca_loadings.csv').to_string(index=False))
print(C[(C.primary)&(C.spec=='joint_distance')].to_string(index=False))
print(E[(E.term=='fdist')&(E['sample']=='binary')][['method','scope','guild','spec','forests','species','pairs','beta','lo','hi','p','p_holm']].to_string(index=False))
