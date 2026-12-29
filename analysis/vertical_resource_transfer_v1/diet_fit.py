"""Global order portfolios, crossfit on documented diet lists, not local selection."""
from pathlib import Path
import numpy as np,pandas as pd,io,json,hashlib
from scipy.optimize import minimize
from scipy.special import logsumexp,expit
P=Path(__file__).parent;R=P.parents[1];A=R.parent/'artifacts/vertical_resources_v1'
B=['mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz']
b=pd.read_csv(P.parent/'trait_interaction_resource_v1/bat_features.csv.gz').dropna(subset=B+['genus']).set_index('accepted_key')
f=pd.read_csv(R/'database/tables/food_links.csv.gz')
d=f[f.source.str.startswith('BatPest',na=False)&f.food_kind.str.contains('DNA',na=False)].copy()
d['order']=d.food.str.extract(r'\(([A-Za-z]+)\)$')[0].replace({'Homoptera':'Hemiptera','Isoptera':'Blattodea','Psocoptera':'Psocodea'})
d=d[d.accepted_key.isin(b.index)&d.order.notna()&d.study.notna()&~d.order.eq('Trombidiformes')].copy()
d['unit']=d.study+'|'+d.country.fillna('unknown')
d=d.drop_duplicates(['accepted_key','unit','food','order'])
d=d[d.accepted_key.isin(d.groupby('accepted_key').food.nunique().loc[lambda x:x>=3].index)]
d.to_csv(P/'training_links.csv.gz',index=False,compression={'method':'gzip','mtime':0})
# Fixed union of training insect orders and five local measured orders. Other orders grouped for independent diet comparisons.
local=['Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera']
orders=sorted(set(d.order)|set(local))+['OTHER']
ix={o:i for i,o in enumerate(orders)}
def qvec(g,unit,prey):
 h=g.drop_duplicates([unit,prey,'order']).copy();h['order']=h.order.where(h.order.isin(ix),'OTHER')
 h['w']=1/h.groupby(unit)[prey].transform('size')/h[unit].nunique()
 q=np.zeros(len(orders))
 for k,v in h.groupby('order').w.sum().items():q[ix[k]]=v
 assert np.isclose(q.sum(),1)
 return q
Q={k:qvec(g,'unit','food') for k,g in d.groupby('accepted_key')}
# External diet datasets: deduplicated distinct prey links within samples, equal samples. No read abundances.
external=[]
e=pd.read_csv(P.parent/'prey_functional_traits_v1/independent_sample_prey_links.csv.gz').rename(columns={'original_order':'order'})
external.append(e[['accepted_key','study','sample','prey','order']])
# Rwanda pooled guano: molecular host uniquely a single accepted species, no conflicting visual species identity.
rr=pd.read_excel(io.BytesIO((A/'rwanda_s1').read_bytes()),sheet_name=0,header=2);rr['sample']=rr.iloc[:,1].ffill()
alias={'Chaerephon pumilus':'mops_pumilus','Mops condylurus':'mops_condylurus','Hipposideros ruber':'hipposideros_ruber','Otomops martiensseni':'otomops_martiensseni','Afronycteris nanus':'afronycteris_nanus'}
rwa=[];excluded=[]
for unit,g in rr.groupby('sample'):
 hosts=g[g.Order.eq('Chiroptera')]
 if hosts.Species.nunique()!=1:excluded.append([unit,'missing_or_multiple_hosts']);continue
 host=hosts.Species.iloc[0];bat=alias.get(host)
 vis=hosts['Visual ID'].dropna()
 if bat is None or any((len(v.split())>1 and v!=host) for v in vis):excluded.append([unit,'unmapped_or_conflicting_visual_host']);continue
 for x in g[~g.Order.eq('Chiroptera')&g.Order.notna()&g.Species.notna()].itertuples():rwa.append([bat,'Rwanda2023',unit,x.Species,x.Order])
RWA=pd.DataFrame(rwa,columns=['accepted_key','study','sample','prey','order'])
external.append(RWA);pd.DataFrame(excluded,columns=['sample','reason']).to_csv(P/'rwanda_exclusions.csv',index=False)
# NH external source identified by both taxonomic host classifiers, never infer from roost name.
nh=pd.read_csv(A/'nh_diet.csv.gz');paths=[A/'NBclassifier_SampleIDs_wMYLU_assigned.csv',A/'VSclassifier_SampleIDs_wMYLU_assigned.csv']
if all(x.exists() for x in paths):
 sets=[]
 for x in paths:
  t=pd.read_csv(x);sets.append(set(t.astype(str).to_numpy().ravel())&set(nh.SampleID))
 host=sets[0]&sets[1]
 q=nh[nh.SampleID.isin(host)&nh.Order.notna()&nh.Class.eq('Insecta')&nh.OTUreads.gt(0)].copy()
 # compare distinct OTUs once across methods; conflicting order labels excluded.
 bad=q.groupby('OTUid').Order.nunique();q=q[~q.OTUid.isin(bad[bad>1].index)]
 q=q.rename(columns={'SampleID':'sample','OTUid':'prey','Order':'order'});q['accepted_key']='myotis_lucifugus';q['study']='NH2022'
 external.append(q[['accepted_key','study','sample','prey','order']])
ext=pd.concat(external,ignore_index=True).dropna(subset=['order','prey','sample']).drop_duplicates()
ext['order']=ext.order.replace({'Homoptera':'Hemiptera','Isoptera':'Blattodea','Psocoptera':'Psocodea'})
ext.to_csv(P/'independent_diet_links.csv.gz',index=False,compression={'method':'gzip','mtime':0})
coverage=ext.groupby(['study','accepted_key']).agg(samples=('sample','nunique'),links=('prey','size'),prey=('prey','nunique')).reset_index();coverage['traits_complete']=coverage.accepted_key.isin(b.index)
coverage.to_csv(P/'independent_coverage.csv',index=False)
# Multinomial conditional documented order portfolio.
keys=sorted(Q);T=np.stack([Q[k] for k in keys]);arms={'generic':[],'mass':[0],'DIII':[0,1],'DV':[0,2],'digits':[0,1,2],'acoustic':[0,3,4],'joint':list(range(5))}
def predict(test,g):
 tr=[k for k in keys if b.loc[k,'genus']!=g];yy=np.stack([Q[k] for k in tr]);N=len(tr);assert N>=10
 prior=(yy.sum(0)+1/len(orders))/(N+1);lp=np.log(prior)
 v=b.loc[tr,B].to_numpy();mu=v.mean(0);sd=v.std(0);sd[sd<1e-10]=1;z=(v-mu)/sd;zt=(b.loc[test,B].to_numpy()-mu)/sd
 out={}
 for arm,ids in arms.items():
  if not ids:out[arm]=np.tile(prior,(len(test),1));continue
  X=z[:,ids];Xt=zt[:,ids];K=len(orders)
  def fun(w):
   s=lp+X@w.reshape(len(ids),K);l=s-logsumexp(s,axis=1,keepdims=True)
   return -np.sum(yy*l)/N+.1*np.dot(w,w),(X.T@(np.exp(l)-yy)/N).ravel()+.2*w
  r=minimize(fun,np.zeros(len(ids)*K),jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-11,'gtol':1e-7});assert r.success
  s=lp+Xt@r.x.reshape(len(ids),K);out[arm]=np.exp(s-logsumexp(s,axis=1,keepdims=True))
 return out,N
# Predict all trait-complete candidate bats, held genus including completely unobserved genera.
port=[];score=[]
for genus,gg in b.groupby('genus'):
 test=gg.index.tolist();pred,N=predict(test,genus)
 for j,k in enumerate(test):
  for arm,m in pred.items():
   p=m[j];assert np.isclose(p.sum(),1)
   for order,v in zip(orders,p):port.append([k,genus,arm,order,v,N])
   if k in Q:score.append(['BatPest',k,genus,arm,-Q[k]@np.log(p),N])
   for study,e in ext[ext.accepted_key.eq(k)].groupby('study'):
    if e['sample'].nunique()<1:continue
    y=qvec(e,'sample','prey')
    score.append([study,k,genus,arm,-y@np.log(p),N])
W=pd.DataFrame(port,columns=['bat','genus','arm','order','weight','training_bats']);W.to_csv(P/'order_portfolios.csv.gz',index=False,compression={'method':'gzip','mtime':0})
S=pd.DataFrame(score,columns=['source','bat','genus','arm','logloss','training_bats']);S.to_csv(P/'order_diet_scores.csv',index=False)
M=S.groupby(['source','arm']).agg(bats=('bat','nunique'),genera=('genus','nunique'),loss=('logloss','mean')).reset_index();M.to_csv(P/'order_diet_summary.csv',index=False)
print('training',len(keys),d.unit.nunique(),len(d),'orders',orders);print(coverage.to_string(index=False));print(M.to_string(index=False))
