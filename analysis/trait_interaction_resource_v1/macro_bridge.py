"""Cross-fitted trait–prey interaction weights projected on common 143 prey surfaces."""
from pathlib import Path
import numpy as np,pandas as pd,json
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
P=Path(__file__).parent;V2=P.parent/'macro_resource_sdm_v2';V1=P.parent/'macro_resource_sdm_v1'
c=pd.read_csv(V2/'analysis_cells.csv').set_index('cell')
prey=pd.read_csv(V2/'prey_candidates.csv').set_index('taxonID').sort_index()
nt=pd.read_csv(V2/'prey_cell_counts.csv.gz').pivot(index='cell',columns='taxonID',values='records').loc[c.index,prey.index]
np_=pd.read_csv(V1/'prey_cell_counts.csv.gz').pivot(index='cell',columns='taxonID',values='records').loc[c.parent,prey.index].set_axis(c.index)
N={'fine':nt,'coarse':np_};A={k:v.gt(0).astype(float) for k,v in N.items()}
R=np.column_stack([np.log1p(c.fine_prey_records),c.fine_prey_richness,np.log1p(c.coarse_prey_records),c.coarse_prey_richness])
F=['bio1','bio4','bio5','bio6','bio12','bio15'];Xc=c[F].to_numpy()
Y=pd.read_csv(V2/'bat_cell_records.csv').pivot(index='cell',columns='accepted_key',values='records').reindex(c.index).fillna(0).gt(0).astype(int)
fixed=pd.read_csv(V2/'species_eligibility.csv').query('eligible==True and v1_trait_fixed==True').bat.tolist()
w=pd.read_csv(P/'projected_weights143.csv.gz')
assert w.groupby(['bat','model']).weight.sum().sub(1).abs().lt(1e-9).all()
assert set(fixed)<=set(w.bat)
arms=['prior','generic','order_joint','mass_full','digits_full','acoustic_full','joint_full','oracle']
def rel(matrix,ww):
 out=np.zeros(len(c))
 for o,g in prey.groupby('order'):
  k=g.index;wt=ww.loc[k];total=wt.sum()
  if total<=1e-15:continue
  out+=total*((matrix[k].to_numpy()@(wt.to_numpy()*len(k)/total)+3)/(matrix[k].sum(axis=1).to_numpy()+3)-1)
 return out
pred=[];diagnostics=[];surface_rows=[]
for b in fixed:
 y=Y[b].to_numpy();port=w[w.bat.eq(b)].pivot(index='taxonID',columns='model',values='weight').loc[prey.index,arms]
 rs={}
 for grain in N:
  for kind in ['raw','conditional_incidence','conditional_logcount']:
   panel=grain+'_'+kind
   matrix=A[grain] if kind!='conditional_logcount' else np.log1p(N[grain])
   feats={m:matrix.to_numpy()@port[m].to_numpy() if kind=='raw' else rel(matrix,port[m]) for m in arms}
   rs[panel]=feats
   for model,x in feats.items():
    q=feats['generic'];diagnostics.append([b,panel,model,np.corrcoef(x,q)[0,1] if x.std()>0 and q.std()>0 else np.nan,float(np.mean(np.abs(x-q))),float(x.std())])
    for cell,v in zip(c.index,x):surface_rows.append([b,panel,model,cell,v])
 for block in sorted(c.block.unique()):
  test=c.block.eq(block).to_numpy();train=~test
  if min(y[train].sum(),len(y[train])-y[train].sum())<5:continue
  z=StandardScaler().fit(Xc[train]).transform(Xc);base=np.column_stack([z,z*z,R])
  base_std=StandardScaler().fit(base[train]).transform(base)
  pbase=LogisticRegression(C=1,max_iter=1500).fit(base_std[train],y[train]).predict_proba(base_std[test])[:,1]
  for panel,fs in rs.items():
   pred.extend((panel,b,block,cell,'reporting',int(t),float(p)) for cell,t,p in zip(c.index[test],y[test],pbase))
   for m,f in fs.items():
    X=np.column_stack([base,f]);X=StandardScaler().fit(X[train]).transform(X)
    p=LogisticRegression(C=1,max_iter=1500).fit(X[train],y[train]).predict_proba(X[test])[:,1]
    pred.extend((panel,b,block,cell,m,int(t),float(v)) for cell,t,v in zip(c.index[test],y[test],p))
 print('macro',b,flush=True)
p=pd.DataFrame(pred,columns=['panel','bat','block','cell','model','y','p'])
assert not p.duplicated(['panel','bat','cell','model']).any()
assert p.groupby(['panel','bat','cell']).model.nunique().eq(9).all()
p['loss']=-(p.y*np.log(p.p.clip(1e-9,1-1e-9))+(1-p.y)*np.log((1-p.p).clip(1e-9,1-1e-9)))
p['brier']=(p.p-p.y)**2
for panel,z in p.groupby('panel'):z[['bat','block','cell','model','y','p']].to_csv(P/f'macro_held_{panel}.csv.gz',index=False,float_format='%.17g',compression={'method':'gzip','mtime':0})
pd.DataFrame(diagnostics,columns=['bat','panel','model','cor_generic','mean_abs_diff_generic','sd']).to_csv(P/'macro_surface_diagnostics.csv',index=False)
# compact resource surface table; all scores can be regenerated from weights and fixed v2 matrices.
s=p.groupby(['panel','bat','model']).agg(loss=('loss','mean'),brier=('brier','mean'),n=('y','size')).reset_index()
s['auc']=p.groupby(['panel','bat','model']).apply(lambda g:roc_auc_score(g.y,g.p),include_groups=False).values
s.to_csv(P/'macro_species_scores.csv',index=False)
o=s.groupby(['panel','model']).agg(n_species=('bat','nunique'),n=('n','sum'),loss=('loss','mean'),brier=('brier','mean'),auc=('auc','mean')).reset_index()
o.to_csv(P/'macro_model_scores.csv',index=False)
rng=np.random.default_rng(20261229);gains=[]
for panel in o.panel.unique():
 z=s[s.panel.eq(panel)]
 for base,alt in [('reporting','generic'),('reporting','joint_full'),('generic','order_joint'),('order_joint','joint_full'),('generic','joint_full'),('mass_full','joint_full'),('generic','oracle'),('reporting','oracle')]:
  a=z[z.model.eq(base)].set_index('bat');b=z[z.model.eq(alt)].set_index('bat');assert a.index.equals(b.index)
  d=a.loss-b.loss
  r=p[(p.panel==panel)&p.model.isin([base,alt])].pivot(index=['bat','block','cell'],columns='model',values='loss').dropna()
  r['gain']=r[base]-r[alt];q=r.reset_index().groupby(['bat','block']).gain.agg(['sum','count'])
  bs=q['sum'].unstack(fill_value=0);bn=q['count'].unstack(fill_value=0)
  draws=rng.multinomial(bs.shape[1],np.repeat(1/bs.shape[1],bs.shape[1]),size=2000)
  num=draws@bs.to_numpy().T;den=draws@bn.to_numpy().T;v=np.nanmean(np.divide(num,den,out=np.full_like(num,np.nan,dtype=float),where=den>0),axis=1)
  gains.append([panel,base,alt,len(d),int((d>0).sum()),d.mean(),np.quantile(v,.025),np.quantile(v,.975),(b.auc-a.auc).mean(),(a.brier-b.brier).mean()])
pd.DataFrame(gains,columns=['panel','base','added','n_species','positive_species','delta_logloss','block_boot_lwr','block_boot_upr','delta_auc','delta_brier']).to_csv(P/'macro_gains.csv',index=False)
print('held predictions',len(p),'fixed species',len(fixed),flush=True)
