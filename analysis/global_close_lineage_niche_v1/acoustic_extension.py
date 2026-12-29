from common import *
# Post-hoc: full acoustic bundle (peak + bandwidth + duration) is explicitly separate
# from peak-only joint cohort; missingness sensitivity extends each block without
# claiming independence from unavailable traits.
r=[];c=[];vrows=[]
A=M[M.complete_climate_diet & M.guild.ne('mixed') & M.index.isin(TI)].dropna(subset=['mass']+CL+CW+D)
sets={'full5':['DIII','DV','peak','bandwidth','duration'],'digits_duration_peak':['DIII','DV','peak','duration'],'digits_only':['DIII','DV'],'peak_only':['peak'],'acoustic3':['peak','bandwidth','duration']}
def fany(Z,X,Y,T,n=None,dfmin=8):
 n=len(Y) if n is None else n
 Y=np.asarray(Y,float)
 if Y.ndim==1:Y=Y[:,None]
 A=np.column_stack([Z,X]);er,r0=ss(Z,Y);e,k=ss(A,Y)
 a=dict(rank=k,base_rank=r0,df=n-k)
 if k-r0!=len(T):return dict(a,status='trait_rank_failure'),None
 if n-k<dfmin:return dict(a,status='insufficient_df'),None
 if er<=1e-10:return dict(a,status='invariant_response'),None
 G=residual(Z,X);G=G/np.sqrt((G*G).sum(0))
 a.update(status='ok',partial_all=1-e/er,adjusted_all=1-(e/(n-k))/(er/(n-r0)),vif_max=float(np.linalg.inv(G.T@G).diagonal().max()),condition=float(np.linalg.cond(G)))
 for lab,ix in [(t,[j]) for j,t in enumerate(T)]+[('digits',[i for i,t in enumerate(T) if t in ['DIII','DV']]),('sound',[i for i,t in enumerate(T) if t in ['peak','bandwidth','duration']])]:
  if not ix:continue
  Xr=np.column_stack([Z,np.delete(X,ix,axis=1)])
  ee,kk=ss(Xr,Y);a['partial_'+lab]=1-e/ee if ee>1e-10 else np.nan
  a['adjusted_'+lab]=1-(e/(n-k))/(ee/(n-kk)) if ee>1e-10 else np.nan
 B=np.linalg.lstsq(A,Y,rcond=None)[0][-len(T):]
 return a,B
def species(q,t,kind,panel,dom,adj,method,guild,group='gg'):
 q=groups(q,group);meta=dict(traitset=kind,panel=panel,domain=dom,adjust=adj,method=method,guild=guild,group=group,**cohort_summary(q),groups=q[group].nunique())
 if len(q)<12 or q[group].nunique()<5:r.append(dict(meta,status='insufficient_overlap'));return
 base=['mass']+(CL if adj=='climate' else [])+(FPC if adj=='food' else [])
 Z=np.column_stack([pd.get_dummies(q[group],dtype=float),z(q[base])]);X=z(q[t])
 if dom=='climate_center':Y=z(q[CL]);names=CL
 elif dom=='climate_width':Y=z(q[CW]);names=CW
 elif dom=='coded_space':Y=q[['open_vs_clutter']].to_numpy();names=['open_vs_clutter']
 else:Y=P[panel].loc[q.index].to_numpy();names=P[panel].columns
 if method=='PGLS0.9':
  L=cholesky(ksub(q.index,.9)+1e-10*np.eye(len(q)),lower=True)
  Z=solve_triangular(L,Z,lower=True);X=solve_triangular(L,X,lower=True);Y=solve_triangular(L,Y,lower=True)
 a,b=fany(Z,X,Y,t);r.append(dict(meta,**a))
 if b is not None:
  for i,tt in enumerate(t):
   for j,k in enumerate(names):c.append(dict(meta,trait=tt,response=k,beta=b[i,j]))
def vert(q,t,kind,method,threshold,adj,panel='atlas'):
 h=VP[(VP.method==method)&(VP.n>=threshold)].merge(q,left_on='bat',right_index=True,validate='many_to_one')
 h['local_group']=h.unit+'|'+h.gg;h=h[h.groupby('local_group').bat.transform('nunique')>=2]
 meta=dict(traitset=kind,method=method,threshold=threshold,adjust=adj,panel=panel,rows=len(h),species=h.bat.nunique(),genera=h.genus.nunique(),families=h.family.nunique(),forests=h.landscape_id.nunique(),groups=h.local_group.nunique())
 if meta['species']<9 or meta['forests']<3 or meta['genera']<5:vrows.append(dict(meta,status='insufficient_overlap'));return
 hc=h.groupby('local_group').bat.transform('size');gc=h[['landscape_id','local_group']].drop_duplicates().groupby('landscape_id').size();w=np.sqrt(1/hc.to_numpy()/h.landscape_id.map(gc).to_numpy()/meta['forests'])
 un=h.drop_duplicates('bat').set_index('bat')
 def x(cols):
  a=pd.DataFrame(z(un[cols]),index=un.index).loc[h.bat].reset_index(drop=True);return (a-a.groupby(h.local_group.to_numpy()).transform('mean')).to_numpy()*w[:,None]
 U=pd.get_dummies(h.bat,dtype=float);rank=np.linalg.matrix_rank(U-U.groupby(h.local_group.to_numpy()).transform('mean'))
 Y=(h.upper_share-h.groupby('local_group').upper_share.transform('mean')).to_numpy()[:,None]*w[:,None]
 base=['mass']+(CL if adj in ['climate','climate_food'] else [])+(FPC if adj in ['food','climate_food'] else [])
 a,b=fany(x(base),x(t),Y,t,n=rank,dfmin=5)
 if b is not None:a.update({f'beta_{tt}':b[i,0] for i,tt in enumerate(t)})
 vrows.append(dict(meta,contrast_rank=rank,**a))
h=pd.read_csv(EXT/'outputs/extended_resource_matrix.csv.gz').set_index('accepted_key')[['open_vs_clutter']]
for kind,t in sets.items():
 q=A.dropna(subset=t)
 for guild in ['all','invertebrate','fruit']:
  u=q if guild=='all' else q[q.guild.eq(guild)]
  for me in ['FE','PGLS0.9']:
   for dom in ['climate_center','climate_width']:species(u,t,kind,'atlas',dom,'none',me,guild)
 for panel in P:
  u=q[q.guild.eq(TYPE[panel])].join(PCs[panel],how='inner')
  for me in ['FE','PGLS0.9']:
   for dom,adj in [('food','climate'),('climate_center','food')]:species(u,t,kind,panel,dom,adj,me,TYPE[panel])
  for method in ['capture','acoustic']:
   for adj in ['climate','climate_food']:vert(u,t,kind,method,5,adj,panel)
 for me in ['FE','PGLS0.9']:
  species(q.join(h,how='inner').dropna(subset=['open_vs_clutter']).query("guild=='invertebrate'"),t,kind,'afrobat_coded','coded_space','climate',me,'invertebrate')
 for th in [5,10]:
  for method in ['capture','acoustic']:
   for adj in ['mass','climate']:vert(q,t,kind,method,th,adj)
# full acoustic cohort compare same rows for simpler sets (no coverage changes)
q=A.dropna(subset=sets['full5'])
for kind,t in [('same5_digits_peak',T),('same5_digits',sets['digits_only']),('same5_acoustic3',sets['acoustic3'])]:
 for me in ['FE','PGLS0.9']:
  for dom in ['climate_center','climate_width']:species(q,t,kind,'atlas',dom,'none',me,'all')
for name,rows in [('acoustic_species_models',r),('acoustic_coefficients',c),('acoustic_vertical_models',vrows)]:
 pd.DataFrame(rows).to_csv(OUT/(name+'.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
R=pd.DataFrame(r);V=pd.DataFrame(vrows)
print(R.query("status=='ok' and panel=='atlas' and guild=='all' and domain=='climate_center'")[['traitset','method','species','genera','adjusted_all','partial_digits','partial_sound','vif_max']].to_string(index=False))
print(R.query("status=='ok' and domain=='food' and panel=='batbase_arthropod_order'")[['traitset','method','species','genera','adjusted_all','partial_digits','partial_sound','vif_max']].to_string(index=False))
print(V.query("status=='ok' and panel=='atlas' and threshold==5 and adjust=='climate'")[['traitset','method','species','genera','forests','adjusted_all','partial_digits','partial_sound','vif_max']].to_string(index=False))
