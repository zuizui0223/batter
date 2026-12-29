"""Macro test with actual trap counts and separate live occurrence record counts."""
from pathlib import Path
import sys,numpy as np,pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'functional_stage_niche_v1'))
from fit import sonar_range,fit,logloss
def detect(f,l):
 ts=np.clip(-20+20*np.log10(l/10)+40*np.log10(np.minimum(1,np.pi*l*f/343.)),-60,0)
 return sonar_range(f,ts)**2
T=pd.read_csv(P/'bat_traits.csv').set_index('bat')
R=P.parent/'trait_interaction_resource_v1'
c=pd.read_csv(R/'catch_cells.csv').query('eligible==True').merge(pd.read_csv(P/'gbif_receipts.csv')[['cell','allbat']],on='cell',validate='one_to_one')
c=c[c.allbat>=5].copy()
xy=c.cell.str.split('_',expand=True).astype(int);c['x']=xy[0];c['ycoord']=xy[1];c['block']=(c.x//3).astype(str)+'_'+(c.ycoord//3).astype(str)
sp=pd.read_csv(P/'gbif_species.csv');sp['bat']=sp.canonical.str.lower().str.replace(' ','_',regex=False).replace({'eptesicus_nilssonii':'cnephaeus_nilssonii','eptesicus_serotinus':'cnephaeus_serotinus'})
assert sp.bat.is_unique
b=pd.read_csv(P/'gbif_bat_counts.csv').merge(sp[['key','bat']],on='key',validate='many_to_one')
b=b[b.cell.isin(c.cell)]
bat=b.groupby('bat').cell.nunique();eligible=sorted(bat[(bat>=4)&(bat<=len(c)-4)&bat.index.isin(T.index)].index)
L=pd.read_csv(P/'logghe_lengths.csv.gz').query("order=='Lepidoptera'").set_index('taxonID')
A=pd.read_csv(R/'catch_cell_taxon.csv.gz')
mat=A.pivot(index='cell',columns='taxonID',values='catch_per_event_equal_site_year').reindex(index=c.cell).fillna(0)
assert mat.columns.isin(L.index).all() and mat.shape[1]==600
size=L.loc[mat.columns,'length_mm'].to_numpy()
clim=pd.read_csv(P.parent/'macro_resource_sdm_v2/analysis_cells.csv')
F=['bio1','bio4','bio5','bio6','bio12','bio15']
c=c.merge(clim[['cell']+F],on='cell',how='left',validate='one_to_one')
c['report']=np.log1p(c.allbat);c['total']=np.log1p(mat.sum(1).reindex(c.cell).to_numpy())
c['coverage']=c.matched_count_fraction
# All candidate Finnish species used for generic reference only, omit focal genus. No use of response labels beyond focal species eligibility.
refs=sp[sp.bat.isin(T.index)].bat.unique()
g=[]
for bat in eligible:
 f=T.loc[bat,'peak_frequency_khz'];other=[v for v in refs if T.loc[v,'genus']!=T.loc[bat,'genus']]
 h=detect(T.loc[other,'peak_frequency_khz'].to_numpy()[:,None],size[None,:]);h/=h.mean(1)[:,None];ref=h.mean(0)
 w=detect(f,size);w/=w.mean();r=w/ref;r/=r.mean()
 z=c.copy();z['bat']=bat;z['y']=z.cell.isin(b[b.bat.eq(bat)].cell).astype(float)
 a=mat.reindex(z.cell).to_numpy()
 z['generic']=np.log((a@ref+.5)/(a.sum(1)+.5))
 z['specific']=np.log((a@w+.5)/(a.sum(1)+.5))
 z['relative']=np.log((a@r+.5)/(a.sum(1)+.5))
 g.append(z)
Z=pd.concat(g,ignore_index=True)
Z.to_csv(P/'finland_features.csv',index=False)
out=[];support=[]
for panel in ['climate','geographic']:
 q=Z.dropna(subset=F) if panel=='climate' else Z
 for bat,d in q.groupby('bat'):
  if min(d.y.sum(),len(d)-d.y.sum())<4:continue
  base=(F if panel=='climate' else ['x','ycoord'])+['report']
  mods={'environment':base,'total':base+['total'],'generic':base+['total','generic'],'specific':base+['total','specific'],'relative':base+['total','relative'],'both':base+['total','generic','relative']}
  for block,te in d.groupby('block'):
   tr=d[d.block.ne(block)]
   if min(tr.y.sum(),len(tr)-tr.y.sum())<2 or tr.block.nunique()<3:continue
   support.append([panel,bat,block,len(tr),len(te),tr.y.sum(),te.y.sum()])
   for ridge in [.1,.5,2.]:
    for model,f in mods.items():
     p=fit(tr,te,f,ridge,weight='cell')
     for rr,v in zip(te.itertuples(),p):
      out.append([panel,ridge,bat,rr.cell,block,rr.y,model,v,logloss(rr.y,v),len(tr)])
S=pd.DataFrame(out,columns=['panel','ridge','bat','cell','block','y','model','p','loss','train_cells']);S.to_csv(P/'finland_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(support,columns=['panel','bat','block','train_cells','test_cells','train_positive','test_positive']).to_csv(P/'finland_fold_support.csv',index=False)
s=S.groupby(['panel','ridge','model','bat']).agg(loss=('loss','mean'),cells=('cell','size')).reset_index()
s.to_csv(P/'finland_species_scores.csv',index=False)
s.groupby(['panel','ridge','model']).agg(loss=('loss','mean'),bats=('bat','nunique'),pairs=('cells','sum')).reset_index().to_csv(P/'finland_scores.csv',index=False)
print('source cells',len(c),'events',c.events.sum(),'counted individuals',c.all_counts.sum(),'bat records',c.allbat.sum(),'eligible',eligible)
print(pd.read_csv(P/'finland_scores.csv').query("ridge==0.5").to_string(index=False))
