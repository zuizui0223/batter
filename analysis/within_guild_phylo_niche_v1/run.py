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
a['block']=a.block+'|'+a.guild
d['block']=d.block+'|'+d.guild
# exact sample definitions (same prior quantitative panels, native >=3-layer profiles)
known=['db_effort','simultaneous_equal_design','published_effort']
sets={}
for m in ['capture','acoustic']:
 sets[('binary',m)]=a[a.method==m]
 sets[('native_effort',m)]=d[(d.method==m)&d.basis.isin(known)]
 sets[('native_all',m)]=d[d.method==m]
guilds=['pooled','fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
cov=[];effects=[];audit=[]
def prep(h,terms,y,lookup):
 q=h[h.key.isin(lookup)].dropna(subset=terms+[y]).copy()
 q=q[q.groupby('block').key.transform('nunique')>=2]
 return q.reset_index(drop=True)
def design(q,terms,y,lookup,mat):
 keys=sorted(q.key.unique());ind=[lookup[k] for k in keys]
 if len(set(ind))!=len(keys):return None
 A=pd.get_dummies(q.key,dtype=float).reindex(columns=keys).values;X=q[terms].values;Y=q[y].values
 # Helmert orthonormal within-block contrasts; no singular fixed-effects design.
 XX=[];YY=[];ZZ=[]
 for ids in q.groupby('block').indices.values():
  H=helmert(len(ids),full=False);XX.append(H@X[ids]);YY.append(H@Y[ids]);ZZ.append(H@A[ids])
 X=np.vstack(XX);Y=np.concatenate(YY);Z=np.vstack(ZZ)
 if len(Y)-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
 return X,Y,np.array([Z@Z.T,Z@mat[np.ix_(ind,ind)]@Z.T])
def solve(des,ratios=None,force_no_phy=False):
 if des is None:return None
 X,Y,H=des;n,p=X.shape
 if ratios is None:
  Q=null_space(X.T);r=Q.T@Y;G=np.array([Q.T@h@Q for h in H]);I=np.eye(len(r))
  def obj(z):
   rr=np.expm1(z) if not force_no_phy else np.r_[np.expm1(z),0.]
   try:
    C=cho_factor(I+np.tensordot(rr,G,axes=1),check_finite=False);return 2*np.log(np.diag(C[0])).sum()+len(r)*np.log(max(r@cho_solve(C,r,check_finite=False)/len(r),1e-15))
   except (ValueError,np.linalg.LinAlgError):return 1e100
  k=1 if force_no_phy else 2
  opts=[minimize(obj,np.full(k,v),bounds=[(0,np.log1p(1e4))]*k,method='L-BFGS-B',options={'maxiter':200,'ftol':1e-10}) for v in [0.,.25,2.]]
  ok=[o for o in opts if o.success and np.isfinite(o.fun)]
  opt=min(ok or opts,key=lambda o:o.fun);ratios=np.expm1(opt.x);ratios=np.r_[ratios,0.] if force_no_phy else ratios
  converged=bool(ok)
 else:converged=True
 try:
  C=cho_factor(np.eye(n)+np.tensordot(ratios,H,axes=1),check_finite=False);W=cho_solve(C,X,check_finite=False);inv=np.linalg.inv(X.T@W);b=inv@W.T@Y;e=Y-X@b
  sig=e@cho_solve(C,e,check_finite=False)/(n-p);se=np.sqrt(np.maximum(np.diag(inv)*sig,0))
  return b,se,ratios,converged
 except (ValueError,np.linalg.LinAlgError):return None
def analyze(h,lab,method,guild,y,spec,terms,tree,primary):
 lookup,mat=(pi,pk) if tree=='mean20' else (ix,K)
 q0=h.dropna(subset=terms+[y]);q=prep(h,terms,y,lookup)
 nsp=q.key.nunique();nf=q.forest.nunique();nb=q.block.nunique()
 row=dict(sample=lab,method=method,guild=guild,outcome=y,spec=spec,tree=tree,primary=primary,raw_rows=len(h),complete_rows=len(q0),missing_tree_taxa=q0[~q0.key.isin(lookup)].key.nunique(),rows=len(q),forests=nf,species=nsp,blocks=nb,fit=False,converged=False,complete_deletions=False)
 cov.append(row)
 if nf<3 or nsp<10:return
 des=design(q,terms,y,lookup,mat);sol=solve(des,force_no_phy=(tree=='no_phy'))
 if sol is None:return
 b,se,rr,conv=sol;row['fit']=True;row['converged']=conv
 vals=[];deletes=[]
 for axis in ['forest','key']:
  dd=[]
  for u in q[axis].unique():
   qr=prep(q[q[axis]!=u],terms,y,lookup);v=solve(design(qr,terms,y,lookup,mat),rr)
   if v is not None:dd.append(v[0])
  if len(dd)==q[axis].nunique() and len(dd)>=3:
   v=np.array(dd);vals.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0)));deletes.append([v.min(0),v.max(0)])
  else:
   vals.append(np.full(len(terms),np.nan));deletes.append([np.full(len(terms),np.nan)]*2)
 row['complete_deletions']=bool(np.isfinite(vals).all());err=np.maximum.reduce([se]+vals);df=min(nf,nsp)-1
 for k,c in enumerate(terms):
  es=err[k] if conv else np.nan;p=2*t.sf(abs(b[k]/es),df) if es>0 and np.isfinite(es) else np.nan;ci=t.ppf(.975,df)*es
  effects.append(dict(sample=lab,method=method,guild=guild,outcome=y,spec=spec,tree=tree,primary=primary,term=c,rows=len(q),forests=nf,species=nsp,beta=b[k],lo=b[k]-ci,hi=b[k]+ci,p=p,se_model=se[k],se_forest=vals[0][k],se_species=vals[1][k],forest_delete_min=deletes[0][0][k],forest_delete_max=deletes[0][1][k],species_delete_min=deletes[1][0][k],species_delete_max=deletes[1][1][k],iid_species_ratio=rr[0],phylo_ratio=rr[1],converged=conv))
for (lab,m),h0 in sets.items():
 for g in guilds:
  h=h0 if g=='pooled' else h0[h0.guild==g]
  for y in (['center'] if lab=='binary' else ['center','width','spread']):
   pri=lab!='native_all' and y!='spread'
   analyze(h,lab,m,g,y,'joint',F,'full',pri)
   if pri:
    analyze(h,lab,m,g,y,'joint',F,'mean20',False)
    # same full-tree cohort and covariates, no phylogenetic component
    analyze(h,lab,m,g,y,'joint',F,'no_phy',False)
   if lab!='native_all':
    for c in F[:3]:analyze(h,lab,m,g,y,c+'_mass',[c,'mass'],'full',False)
   print(lab,m,g,y,flush=True)
C=pd.DataFrame(cov);E=pd.DataFrame(effects);E['p_holm']=np.nan
sel=E.primary & E.term.isin(F[:3]) & E.p.notna()
if sel.any():
 p=E.loc[sel,"p"].sort_values();E.loc[p.index,"p_holm"]=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
C.to_csv(O/'coverage.csv',index=False);E.to_csv(O/'effects.csv',index=False)
print('primary tests',sel.sum())
print(E[E.primary & E.term.isin(F[:3])][['sample','method','guild','outcome','term','forests','species','beta','lo','hi','p','p_holm']].to_string(index=False))
# Post-fit diagnostic: same trait-complete cohort, nested regressions to separate
# changes in covariate adjustment from changes in taxon support. Not confirmatory.
cov=[];effects=[];cor=[]
for m,g in [('capture','fruit'),('acoustic','aerial'),('capture','pooled'),('acoustic','pooled')]:
 h=sets[('binary',m)];h=h if g=='pooled' else h[h.guild==g]
 q=prep(h,F,'center',ix)
 x=q[F]-q.groupby('block')[F].transform('mean')
 for c in F:
  for v in F:
   cor.append(dict(method=m,guild=g,trait_a=c,trait_b=v,within_panel_r=x[c].corr(x[v])))
 for title,term in [('band_mass_matched',['band','mass']),('band_peak_mass_matched',['band','peak','mass']),('band_finger_mass_matched',['band','finger','mass'])]:
  analyze(q,'binary',m,g,'center',title,term,'full',False)
pd.DataFrame(cov).to_csv(O/'matched_coverage.csv',index=False)
pd.DataFrame(effects).to_csv(O/'matched_effects.csv',index=False)
pd.DataFrame(cor).to_csv(O/'within_panel_trait_correlations.csv',index=False)
