"""Independent diet and realized measured-resource transfer. No stage success probabilities."""
from pathlib import Path
import numpy as np,pandas as pd,json,sys
from scipy.optimize import minimize
from scipy.special import logsumexp
P=Path(__file__).resolve().parent;R=P.parents[1]
sys.path.insert(0,str(P.parent/'functional_stage_niche_v1'))
from fit import sonar_range,fit as binfit,logloss,add_phys,BASE
F=['mass_g','peak_frequency_khz','aspect_ratio','wing_loading_N_m2']
T=pd.read_csv(P/'bat_traits.csv').set_index('bat')
D=pd.read_csv(P/'training_links.csv.gz'); M=pd.read_csv(P/'montana_links.csv.gz');C=pd.read_csv(P/'china_links.csv')
L=pd.read_csv(P/'logghe_lengths.csv.gz')
ORD=sorted(set(D.order)|{'Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera'})+['OTHER']; ix={v:i for i,v in enumerate(ORD)}
# Fixed physical transform from PR167. Explicitly use relative effective area rather than probability.
def detect(freq,length):
 f=np.asarray(freq);l=np.asarray(length)
 ts=np.clip(-20+20*np.log10(l/10)+40*np.log10(np.minimum(1,np.pi*l*f/343.)),-60,0)
 return sonar_range(f,ts)**2
def order_vec(g,unit,prey):
 g=g.drop_duplicates([unit,prey,'order']).copy()
 g['order']=g.order.where(g.order.isin(ix),'OTHER')
 g['w']=1/g.groupby(unit)[prey].transform('size')/g[unit].nunique()
 a=np.zeros(len(ORD))
 for k,v in g.groupby('order').w.sum().items():a[ix[k]]=v
 assert np.isclose(a.sum(),1)
 return a
Q={k:order_vec(g,'unit','prey') for k,g in D.groupby('bat')}
key=sorted(Q)
# Independent mean detected-area per order from full published length distribution, unavailable orders neutral.
O=np.ones((len(T),len(ORD)))
for j,k in enumerate(ORD):
 sizes=L.loc[L.order.eq(k),'length_mm'].to_numpy()
 if len(sizes)>=5:O[:,j]=detect(T.peak_frequency_khz.to_numpy()[:,None],sizes[None,:]).mean(1)
valid=np.array([sum(L.order.eq(k))>=5 for k in ORD])
O[:,valid]/=O[:,valid].mean(1)[:,None]
O=pd.DataFrame(O,index=T.index,columns=ORD)
arms={'generic':[],'mass':[0],'acoustic':[0,1],'wing':[0,2,3],'joint':[0,1,2,3]}
def portfolio(held_genus,targets,lam=.5):
 train=[k for k in key if T.loc[k,'genus']!=held_genus]
 assert len(train)>=10 and not set(T.loc[train,'genus'])&{held_genus}
 y=np.stack([Q[k] for k in train]);N=len(train);prior=(y.sum(0)+1/len(ORD))/(N+1);lp=np.log(prior)
 v=np.log(T.loc[train,F].to_numpy());mu=v.mean(0);sd=v.std(0);sd[sd<1e-10]=1
 x=(v-mu)/sd;xt=(np.log(T.loc[targets,F].to_numpy())-mu)/sd
 ret={}
 for nm,ids in arms.items():
  if not ids:ret[nm]=np.tile(prior,(len(targets),1));continue
  a=x[:,ids];b=xt[:,ids];K=len(ORD)
  def fun(w):
   s=lp+a@w.reshape(len(ids),K);l=s-logsumexp(s,axis=1,keepdims=True)
   return -np.sum(y*l)/N+lam/2*np.dot(w,w),(a.T@(np.exp(l)-y)/N).ravel()+lam*w
  r=minimize(fun,np.zeros(len(ids)*K),jac=True,method='L-BFGS-B',options={'maxiter':500,'ftol':1e-12,'gtol':1e-8})
  if not r.success:
   r=minimize(fun,np.zeros(len(ids)*K),jac=True,method='BFGS',options={'maxiter':1000,'gtol':1e-6})
  assert r.success,r.message
  s=lp+b@r.x.reshape(len(ids),K);ret[nm]=np.exp(s-logsumexp(s,axis=1,keepdims=True))
 ref=O.loc[train].mean().to_numpy()
 raw=prior*O.loc[targets].to_numpy()
 rel=raw/ref
 ret['physical_raw']=raw/raw.sum(1)[:,None]
 ret['physical_relative']=rel/rel.sum(1)[:,None]
 return {nm:pd.DataFrame(v,index=targets,columns=ORD) for nm,v in ret.items()},train
out=[]; cases=[]
# test observed genus-level detections only primary, ASV-level separate. China FOO incidence weights (not reads).
for cohort in ['primary','asv']:
 q=M[M.primary&M.prey_genus.notna()] if cohort=='primary' else M
 q=q.copy();q['prey']=q.prey_genus if cohort=='primary' else q.asv
 for (bat,cl),g in q.groupby(['bat','cluster']):
  y=order_vec(g,'sample','prey');cases.append(['Montana_'+cohort,cl,bat,g['sample'].nunique(),len(g.drop_duplicates(['sample','prey'])),y])
for bat,g in C.groupby('bat'):
 y=np.zeros(len(ORD))
 for ord,v in g.groupby('order').foo.sum().items():y[ix.get(ord,ix['OTHER'])]=v
 y/=y.sum();cases.append(['China_FOO','all',bat,1,len(g),y])
for b,y in Q.items():cases.append(['BatPest','all',b,1,len(D[D.bat.eq(b)]),y])
portrows=[]
for source,cl,bat,n,links,y in cases:
 if bat not in T.index:continue
 genus=T.loc[bat,'genus']
 for lam in [.1,.5,2.]:
  weights,tr=portfolio(genus,[bat],lam)
  for nm,v in weights.items():
   pp=v.iloc[0].to_numpy()
   assert np.isclose(pp.sum(),1)
   out.append([source,cl,bat,genus,n,links,lam,nm,-y@np.log(pp),len(tr)])
   if source!='BatPest':
    for ord,v0,y0 in zip(ORD,pp,y):portrows.append([source,cl,bat,lam,nm,ord,v0,y0])
pd.DataFrame(portrows,columns=['source','cluster','bat','ridge','model','order','p','y']).to_csv(P/'diet_portfolio_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
S=pd.DataFrame(out,columns=['source','cluster','bat','genus','samples','links','ridge','model','loss','train_bats'])
S.to_csv(P/'diet_case_scores.csv',index=False)
S.groupby(['source','ridge','model','bat']).loss.mean().reset_index().groupby(['source','ridge','model']).agg(loss=('loss','mean'),bats=('bat','nunique')).reset_index().to_csv(P/'diet_scores.csv',index=False)
# Independent measured voucher lengths; strict held-genus AND cluster candidate construction.
V=pd.read_csv(P/'voucher_lengths.csv').set_index('asv')
m=M[M.primary&M.prey_genus.notna()&M.bat.isin(T.index)].copy()
m=m.merge(T[['genus']],left_on='bat',right_index=True)
allcounts=[]; scores=[]
for (cl,gen),te in m.groupby(['cluster','genus']):
 tr=m[m.cluster.ne(cl)&m.genus.ne(gen)].drop_duplicates(['bat','sample','asv']);assert not set(tr.genus)&set(te.genus) and not set(tr.cluster)&set(te.cluster)
 tr=tr[tr.asv.isin(V.index)]
 # candidate only observed in training and measured; each training species contributes equal total.
 if tr.genus.nunique()<2:continue
 tr['w']=1/tr.groupby(['bat','sample']).asv.transform('size')/tr.groupby('bat')['sample'].transform('nunique')/tr.bat.nunique()
 a=tr.groupby('asv').w.sum();v=V.loc[a.index];prior=(a.to_numpy()+.1/len(a));prior/=prior.sum()
 train_bats=tr.bat.unique()
 geom=detect(T.loc[train_bats,'peak_frequency_khz'].to_numpy()[:,None],v.length_mm.to_numpy()[None,:])
 geom/=geom.mean(1)[:,None];ref=geom.mean(0)
 for bat,g in te.groupby('bat'):
  phys=detect(T.loc[bat,'peak_frequency_khz'],v.length_mm.to_numpy());phys/=phys.mean()
  arms0={'uniform':np.ones(len(a)), 'generic':prior,'generic_size':prior*ref,'specific_size':prior*phys,'relative_size':prior*phys/ref}
  for sample,d in g.groupby('sample'):
   all_asv=set(d.asv);meas=all_asv&set(V.index);hit=all_asv&set(a.index)
   allcounts.append([cl,gen,bat,sample,len(all_asv),len(meas),len(hit),len(a),tr.genus.nunique(),len(train_bats)])
   if not hit:continue
   j=a.index.get_indexer(sorted(hit))
   for nm,pr in arms0.items():
    pr=pr/pr.sum();scores.append([cl,gen,bat,sample,nm,-np.log(pr[j]).mean(),len(hit),len(a)])
A=pd.DataFrame(allcounts,columns=['cluster','genus','bat','sample','all_asv','measured_asv','candidate_hits','candidates','train_genera','train_bats']);A.to_csv(P/'voucher_support.csv',index=False)
V0=pd.DataFrame(scores,columns=['cluster','genus','bat','sample','model','loss','hits','candidates'])
V0.to_csv(P/'voucher_scores_rows.csv',index=False)
V0.groupby(['model','bat','cluster']).loss.mean().reset_index().groupby(['model','bat']).loss.mean().reset_index().groupby('model').agg(loss=('loss','mean'),bats=('bat','nunique')).reset_index().to_csv(P/'voucher_scores.csv',index=False)
# Actual Italian family counts with independent family-length distributions and generic order diet portfolio, no guessed resource.
z=pd.read_csv(P.parent/'vertical_resource_transfer_v1/height_counts.csv.gz').query("project=='Apennines' and rank=='family'")
z=z[z.layer.isin(['upper','lower'])].copy();assert z.effort.gt(0).all()
fam=z[['order','family']].drop_duplicates().sort_values(['order','family']).reset_index(drop=True)
sizes=[];sources=[]
for r in fam.itertuples():
 v=L.loc[L.order.eq(r.order)&L.family.eq(r.family),'length_mm'].to_numpy()
 if len(v)>=5:src='family'
 else:
  v=L.loc[L.order.eq(r.order),'length_mm'].to_numpy()
  src='order' if len(v)>=5 else 'neutral'
 sizes.append(v);sources.append(src)
fam['length_source']=sources;fam['n_trait_species']=[len(v) for v in sizes];fam.to_csv(P/'italy_family_support.csv',index=False)
b=pd.read_csv(P.parent/'functional_stage_niche_v1/local_cases.csv');b=b[b.bat.isin(T.index)].copy()
b['openness']=(b['u_Clear_canopy_%']-b['l_Clear_canopy_%'])/100
b=add_phys(b)
def ct(r,layer):
 y=z[(z.unit==r)&z.layer.eq(layer)].groupby(['order','family']).apply(lambda q:q['count'].sum()/q.effort.iloc[0],include_groups=False)
 return np.array([y.get((q.order,q.family),0) for q in fam.itertuples()])
U=np.stack([ct(r,'upper') for r in b.Plot]);V0=np.stack([ct(r,'lower') for r in b.Plot])
b['total']=np.log((U.sum(1)+.5)/(V0.sum(1)+.5));b['access']=b.clearance*b.openness
b['i']=np.arange(len(b))
pout=[]
for cohort in ['all','stable']:
 q=b if cohort=='all' else b[b.positive_plots.ge(3)]
 for (plot,genus),te0 in q.groupby(['Plot','genus']):
  tr0=q[q.Plot.ne(plot)&q.genus.ne(genus)];assert not set(tr0.genus)&set(te0.genus) and not set(tr0.Plot)&set(te0.Plot)
  if tr0.bat.nunique()<2:continue
  batlist=sorted(set(tr0.bat)|set(te0.bat))
  for lam in [.1,.5,2.]:
   ports,train=portfolio(genus,batlist,lam)
   ff=np.array([np.mean(detect(T.loc[batlist,'peak_frequency_khz'].to_numpy()[:,None],v[None,:]),axis=1) if len(v)>=5 else np.ones(len(batlist)) for v in sizes]).T
   fref=np.array([np.mean(detect(T.loc[train,'peak_frequency_khz'].to_numpy()[:,None],v[None,:]),axis=1).mean() if len(v)>=5 else 1 for v in sizes])
   relative=ff/fref;relative/=relative.mean(1)[:,None]
   fref/=fref.mean()
   tr=tr0.copy();te=te0.copy()
   for q0 in [tr,te]:
    for k in ('generic','acoustic','wing','joint'):
     w=ports[k].reindex(index=q0.bat,columns=fam.order).to_numpy();w/=w.mean(1)[:,None]
     un=U[q0.i.to_numpy()];lo=V0[q0.i.to_numpy()]
     q0[k+'_weighted']=np.log(((un*w).sum(1)+.5)/((lo*w).sum(1)+.5))
    r=relative[[batlist.index(x) for x in q0.bat]]
    g=ports['generic'].reindex(index=q0.bat,columns=fam.order).to_numpy();g/=g.mean(1)[:,None]
    for nm,w in [('generic_size',g*fref),('specific_size',g*r),('joint_size',ports['joint'].reindex(index=q0.bat,columns=fam.order).to_numpy()*r)]:
     w/=w.mean(1)[:,None]
     q0[nm]=np.log(((un*w).sum(1)+.5)/((lo*w).sum(1)+.5))
   base=BASE+['openness','total']
   models={'direct':base,'generic':base+['generic_weighted'],'acoustic':base+['acoustic_weighted'],'wing':base+['wing_weighted'],'joint':base+['joint_weighted'],'generic_size':base+['generic_weighted','generic_size'],'specific_size':base+['generic_weighted','specific_size'],'joint_size':base+['generic_weighted','joint_size'],'joint_access':base+['generic_weighted','joint_size','access']}
   for nm,f in models.items():
    pp=binfit(tr,te,f,lam,weight='bat')
    for rr,p in zip(te.itertuples(),pp):pout.append([cohort,lam,rr.Plot,rr.bat,rr.genus,rr.n,rr.y,nm,p,logloss(rr.y,p),tr.bat.nunique(),len(train)])
J=pd.DataFrame(pout,columns=['cohort','ridge','plot','bat','genus','passes','y','model','p','loss','train_species','diet_train_species']);J.to_csv(P/'italy_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
J.groupby(['cohort','ridge','model','bat']).loss.mean().reset_index().groupby(['cohort','ridge','model']).agg(loss=('loss','mean'),bats=('bat','nunique')).reset_index().to_csv(P/'italy_scores.csv',index=False)
print('diet primary',pd.read_csv(P/'diet_scores.csv').query("ridge==0.5 and source in ['Montana_primary','China_FOO','BatPest']").to_string(index=False))
print('voucher',pd.read_csv(P/'voucher_scores.csv').to_string(index=False),len(A),A.candidate_hits.sum(),A.all_asv.sum())
print('Italy',pd.read_csv(P/'italy_scores.csv').query("ridge==0.5").to_string(index=False))
