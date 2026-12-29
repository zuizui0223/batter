"""Independent survey quantity versus source-excluded geographic reporting; moth-only."""
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import spearmanr
P=Path(__file__).parent;V2=P.parent/'macro_resource_sdm_v2'
cells=pd.read_csv(P/'catch_cells.csv').query('eligible==True').set_index('cell')
m=pd.read_csv(P/'catch_cell_taxon.csv.gz')
cand=pd.read_csv(V2/'prey_candidates.csv').query("order=='Lepidoptera'").set_index('taxonID').sort_index()
q=pd.read_csv(P/'proxy_cell_counts.csv.gz')
assert len(q)==q.cell.nunique()*len(cand)
assert (q.total_records-q.nocturna_records==q.independent_records).all() and q.independent_records.ge(0).all()
g={k:q.pivot(index='cell',columns='taxonID',values=k).reindex(columns=cand.index) for k in ['total_records','nocturna_records','independent_records']}
rate=m.pivot(index='cell',columns='taxonID',values='catch_per_event_equal_site_year').reindex(index=g['independent_records'].index,columns=cand.index).fillna(0)
cindex=rate.index
g={k:v.loc[cindex] for k,v in g.items()}
# geographic query zeros mean unsupported reporting, not biological absence; retain in audit, exclude from relative ranks.
good=rate.sum(axis=1).gt(0)&g['independent_records'].sum(axis=1).gt(0)
r=rate.loc[good];gg={k:v.loc[good] for k,v in g.items()}
def sp(x,y):
 x=np.asarray(x);y=np.asarray(y)
 return float(spearmanr(x,y).statistic) if len(x)>=3 and np.std(x)>0 and np.std(y)>0 else np.nan
def share(x):return x.div(x.sum(axis=1).replace(0,np.nan),axis=0)
rs=share(r);gs=share(gg['independent_records'])
metrics=[]
for cell in r.index:
 v=r.loc[cell]
 metrics.append({'cell':cell,'caught_candidate_taxa':int(v.gt(0).sum()),'gbif_independent_candidate_taxa':int(gg['independent_records'].loc[cell].gt(0).sum()),'spearman_independent_count':sp(v,gg['independent_records'].loc[cell]),'spearman_independent_incidence':sp(v,gg['independent_records'].loc[cell].gt(0).astype(int)),'spearman_total_gbif':sp(v,gg['total_records'].loc[cell]),'spearman_nocturna_records':sp(v,gg['nocturna_records'].loc[cell])})
cm=pd.DataFrame(metrics);cm.to_csv(P/'proxy_within_cell_scores.csv',index=False)
tm=[]
for k in cand.index:
 if r[k].gt(0).sum()<5:continue
 tm.append({'taxonID':k,'prey':cand.loc[k,'prey'],'catch_positive_cells':int(r[k].gt(0).sum()),'independent_positive_cells':int(gg['independent_records'][k].gt(0).sum()),'spearman_catch_rate_count':sp(r[k],gg['independent_records'][k]),'spearman_catch_rate_incidence':sp(r[k],gg['independent_records'][k].gt(0).astype(int)),'spearman_relative_catch_reporting':sp(rs[k],gs[k]),'spearman_catch_total_gbif':sp(r[k],gg['total_records'][k])})
tm=pd.DataFrame(tm);tm.to_csv(P/'proxy_within_taxon_scores.csv',index=False)
audit=pd.DataFrame({'cell':cindex,'matched_candidate_catch_rate':rate.sum(axis=1),'gbif_total_records':g['total_records'].sum(axis=1),'gbif_nocturna_records':g['nocturna_records'].sum(axis=1),'gbif_source_excluded_records':g['independent_records'].sum(axis=1),'relative_comparison_eligible':good})
audit.to_csv(P/'proxy_comparison_support.csv',index=False)
# Actual moth catch surface projected using held-genus trait interaction posterior weights.
npz=np.load(P/'held_genus_moth_weights.npz');ids=npz['taxonID'];order=npz['model'];bats=npz['bat'];ws=npz['weights']
M=m.pivot(index='cell',columns='taxonID',values='catch_per_event_equal_site_year').reindex(index=cells.index,columns=ids).fillna(0)
obs=M.gt(0).any(axis=0).to_numpy();assert obs.sum()==600
M=M.loc[:,obs];ret=[]
for bat in sorted(set(bats)):
 rm={}
 for row in np.where(bats==bat)[0]:
  val=ws[row,obs];total=val.sum()
  if total<=1e-15:continue
  ww=val/total
  a=M.to_numpy()@ww;rel=a/M.sum(axis=1).to_numpy()*len(ww)
  rm[str(order[row])]=(a,rel,total)
 if 'generic' not in rm:continue
 for arm,(a,rel,total) in rm.items():
  aa,rr,_=rm['generic'];ret.append([bat,arm,total,sp(a,aa),sp(rel,rr),sp(a,M.sum(axis=1)),sp(rel,M.sum(axis=1)),float(np.mean(np.abs(rel-rr)))])
df=pd.DataFrame(ret,columns=['bat','model','full_pool_mass_in_observed_moths','raw_catch_spearman_generic','relative_catch_spearman_generic','raw_catch_spearman_total','relative_catch_spearman_total','relative_mean_absdiff_generic'])
df.to_csv(P/'catch_surface_diagnostics.csv',index=False)
# common geographic support only: no forced SDM at 3 spatial blocks
bc=pd.read_csv(V2/'analysis_cells.csv');over=bc[bc.cell.isin(cells.index)]
b=pd.read_csv(V2/'bat_cell_records.csv')
fixed=pd.read_csv(V2/'species_eligibility.csv').query('eligible==True and v1_trait_fixed==True').bat.tolist()
y=b[b.cell.isin(over.cell)].pivot(index='cell',columns='accepted_key',values='records').reindex(index=over.cell,columns=fixed).fillna(0).gt(0)
support=pd.DataFrame({'bat':fixed,'positive_cells':y.sum(axis=0).loc[fixed].values,'background_cells':len(over)-y.sum(axis=0).loc[fixed].values})
support.to_csv(P/'catch_bat_overlap_support.csv',index=False)
summ={'catch_cells':len(cells),'proxy_queried_cells':len(rate),'independent_nonzero_cells':int(g['independent_records'].sum(axis=1).gt(0).sum()),'compared_cells':int(good.sum()),'candidate_moths':len(cand),'caught_candidate_moths':int(rate.gt(0).any().sum()),'taxa_with_ge5_positive_catch_cells':len(tm),'gbif_total_record_count':int(q.total_records.sum()),'gbif_nocturna_record_count':int(q.nocturna_records.sum()),'gbif_independent_record_count':int(q.independent_records.sum()),'cell_cor_medians':{col:float(cm[col].median()) for col in cm if col.startswith('spearman')},'cell_cor_n':{col:int(cm[col].notna().sum()) for col in cm if col.startswith('spearman')},'taxon_cor_medians':{col:float(tm[col].median()) for col in tm if col.startswith('spearman')},'taxon_cor_n':{col:int(tm[col].notna().sum()) for col in tm if col.startswith('spearman')},'catch_surface_joint_medians':df.query("model=='joint_full'").select_dtypes('number').median().to_dict(),'common_bat_cells':len(over),'common_bat_blocks':over.block.nunique(),'bats_with_ge10_pos_bg':int((support.positive_cells.ge(10)&support.background_cells.ge(10)).sum())}
(P/'catch_comparison_summary.json').write_text(json.dumps(summ,indent=2));print(json.dumps(summ,indent=2))
