"""Secondary macro bridge: isolate selection weights; availability applied once, outside diet model."""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.special import softmax
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
P=Path(__file__).parent;V=P.parent/'macro_resource_sdm_v2';V1=P.parent/'macro_resource_sdm_v1';D=P.parent/'trait_interaction_resource_v1'
B=['mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz'];E=['size_center','forest_center','dispersal_center']
p=pd.read_csv(V/'prey_candidates.csv').sort_values('taxonID').reset_index(drop=True);keys=p.taxonID.to_numpy()
X=p[E].apply(lambda v:(v-v.mean())/v.std()).fillna(0).to_numpy();orders=[np.flatnonzero(p.order.eq(o)) for o in sorted(p.order.unique())]
b=pd.read_csv(D/'bat_features.csv.gz').set_index('accepted_key')
mods={(x['held'],x['arm']):x for x in json.loads((P/'models.json').read_text()) if x['split']=='genus'}
arms={'generic_avail':[],'traits_avail':list(range(5)),'mass_avail':[0],'dIII_avail':[0,1],'dV_avail':[0,2],'acoustic_avail':[0,3,4]}
c=pd.read_csv(V/'analysis_cells.csv').set_index('cell')
Y=pd.read_csv(V/'bat_cell_records.csv').pivot(index='cell',columns='accepted_key',values='records').reindex(c.index).fillna(0).gt(0).astype(int)
fine=pd.read_csv(V/'prey_cell_counts.csv.gz').pivot(index='cell',columns='taxonID',values='records').loc[c.index,keys].to_numpy()
coarse=pd.read_csv(V1/'prey_cell_counts.csv.gz').pivot(index='cell',columns='taxonID',values='records').loc[c.parent,keys].to_numpy()
R=np.column_stack([np.log1p(c.fine_prey_records),c.fine_prey_richness,np.log1p(c.coarse_prey_records),c.coarse_prey_richness]);Z=c[['bio1','bio4','bio5','bio6','bio12','bio15']].to_numpy()
fixed=pd.read_csv(V/'species_eligibility.csv').query('eligible==True and v1_trait_fixed==True').bat.tolist()
pred=[];surfaces=[];support=[]
for bat in fixed:
 genus=b.loc[bat,'genus']
 if (genus,'generic_avail') not in mods: support.append([bat,False,'no held-genus model']);continue
 support.append([bat,True,'held-genus model'])
 generic=mods[(genus,'generic_avail')];prior=np.exp(generic['logprior']);prior/=prior.sum()
 order_mass=np.array([prior[ii].sum() for ii in orders]);beta=generic['coef'][-1]
 weights={}
 for arm,ids in arms.items():
  m=mods[(genus,arm)];v=np.asarray(m['coef']);z=(b.loc[bat,B].to_numpy(float)-np.asarray(m['mu']))/np.asarray(m['sd'])
  s=np.asarray(m['logprior'])+X@v[:3]
  if ids:s+=z[ids]@v[3:3+3*len(ids)].reshape(len(ids),3)@X.T
  w=np.zeros(len(keys))
  for ii,mass in zip(orders,order_mass):w[ii]=softmax(s[ii])*mass
  assert np.isclose(w.sum(),1)
  weights[arm]=w
 y=Y[bat].to_numpy()
 for grain,raw in [('fine',fine),('coarse',coarse)]:
  A=np.expm1(beta*np.log1p(raw))
  for kind in ['raw','relative']:
   panel=grain+'_'+kind;F={}
   for arm,w in weights.items():
    if kind=='raw':f=A@w
    else:
     f=np.zeros(len(c))
     for ii,mass in zip(orders,order_mass):
      f+=mass*((A[:,ii]@(w[ii]*len(ii)/mass)+3)/(A[:,ii].sum(1)+3)-1)
    F[arm]=f
    for cell,val in zip(c.index,f):surfaces.append([panel,bat,arm,cell,val,beta])
   for block in sorted(c.block.unique()):
    test=c.block.eq(block).to_numpy();train=~test
    if min(y[train].sum(),len(y[train])-y[train].sum())<5:continue
    z=StandardScaler().fit(Z[train]).transform(Z);base=np.column_stack([z,z*z,R])
    for arm,f in [('reporting',None),*F.items()]:
     D=base if f is None else np.column_stack([base,f]);D=StandardScaler().fit(D[train]).transform(D)
     pr=LogisticRegression(C=1,max_iter=1500).fit(D[train],y[train]).predict_proba(D[test])[:,1]
     pred.extend((panel,bat,block,cell,arm,int(t),float(v)) for cell,t,v in zip(c.index[test],y[test],pr))
S=pd.DataFrame(pred,columns=['panel','bat','block','cell','arm','y','p'])
assert S.groupby(['panel','bat','cell']).arm.nunique().eq(len(arms)+1).all()
S['loss']=-(S.y*np.log(S.p.clip(1e-9,1-1e-9))+(1-S.y)*np.log((1-S.p).clip(1e-9,1-1e-9)))
S['brier']=(S.y-S.p)**2
S.to_csv(P/'macro_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(surfaces,columns=['panel','bat','arm','cell','resource_score','generic_beta']).to_csv(P/'macro_surfaces.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(support,columns=['bat','eligible','reason']).to_csv(P/'macro_support.csv',index=False)
M=S.groupby(['panel','bat','arm']).agg(loss=('loss','mean'),brier=('brier','mean'),n=('y','size')).reset_index()
M['auc']=S.groupby(['panel','bat','arm']).apply(lambda x:roc_auc_score(x.y,x.p),include_groups=False).values
M.to_csv(P/'macro_species_scores.csv',index=False)
O=M.groupby(['panel','arm']).agg(bats=('bat','nunique'),n=('n','sum'),loss=('loss','mean'),auc=('auc','mean')).reset_index()
O.to_csv(P/'macro_scores.csv',index=False)
G=[]
for panel in S.panel.unique():
 m=M[M.panel.eq(panel)].pivot(index='bat',columns='arm',values='loss')
 for base,alt in [('reporting','generic_avail')]+[('generic_avail',a) for a in arms if a!='generic_avail']:
  d=m[base]-m[alt];G.append([panel,base,alt,len(d),d.mean(),sum(d>0)])
g=pd.DataFrame(G,columns=['panel','base','added','bats','mean_gain','positive_bats']);g.to_csv(P/'macro_gains.csv',index=False);print(g.to_string(index=False))
