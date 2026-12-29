from pathlib import Path
import pandas as pd,numpy as np,json,gzip
P=Path(__file__).parent;V2=P.parent/'macro_resource_sdm_v2'
cand=pd.read_csv(P/'full_candidates.csv.gz');assert len(cand)==4874 and cand.taxonID.is_unique
tr=pd.read_csv(P/'training_eligibility.csv');assert len(tr)==21 and tr.genus.nunique()==9
b=pd.read_csv(P/'bat_features.csv.gz').set_index('accepted_key')
co=json.loads((P/'diet_model_coefficients.json').read_text());sc=pd.read_csv(P/'diet_species_scores.csv');hp=pd.read_csv(P/'held_positive_predictions.csv.gz')
assert not hp.duplicated(['group','held','bat','model','taxonID']).any()
assert hp.groupby(['group','held','bat','model']).observed_weight.sum().sub(1).abs().lt(1e-9).all()
for f in co:
 group='genus' if f['group']=='external_genus' else f['group']
 assert (b.loc[f['train_bats'],group]!=f['held']).all()
 assert len(f['train_bats'])>=10
hp['loss']=-hp.observed_weight*np.log(hp.predicted_prob)
v=hp.groupby(['group','held','bat','model']).loss.sum().reset_index().merge(sc,on=['group','held','bat','model'])
assert np.allclose(v.loss,v.logloss,atol=1e-9)
pw=pd.read_csv(P/'projected_weights143.csv.gz');assert pw.groupby(['bat','model']).weight.sum().sub(1).abs().lt(1e-9).all()
assert pw.groupby(['bat','model']).taxonID.nunique().eq(143).all()
c=pd.read_csv(V2/'analysis_cells.csv')
n=0
for f in sorted(P.glob('macro_held_*.csv.gz')):
 panel=f.name.removeprefix('macro_held_').removesuffix('.csv.gz')
 p=pd.read_csv(f,float_precision='round_trip');n+=len(p)
 assert not p.duplicated(['bat','cell','model']).any() and p.p.between(0,1).all()
 assert p.groupby(['bat','cell']).model.nunique().eq(9).all()
 assert p.merge(c[['cell','block']],on='cell',suffixes=('','_check')).eval('block==block_check').all()
 p['loss']=-(p.y*np.log(p.p.clip(1e-9,1-1e-9))+(1-p.y)*np.log((1-p.p).clip(1e-9,1-1e-9)))
 a=p.groupby(['bat','model']).loss.mean().reset_index()
 z=pd.read_csv(P/'macro_species_scores.csv').query('panel==@panel').merge(a,on=['bat','model'],suffixes=('','_check'))
 assert np.allclose(z.loss,z.loss_check,atol=1e-9)
receipt=json.loads((P/'catch_receipt.json').read_text());ca=pd.read_csv(P/'catch_cells.csv');ct=pd.read_csv(P/'catch_cell_taxon.csv.gz')
assert ca.events.sum()==receipt['distinct_events'] and ca.all_counts.sum()==receipt['all_count_sum']
assert ct['count'].sum()==receipt['matched_counts'] and ct.taxonID.nunique()==receipt['matched_taxa']
assert (ca.matched_counts<=ca.all_counts).all() and ct.catch_per_event_equal_site_year.ge(0).all()
q=pd.read_csv(P/'proxy_cell_counts.csv.gz')
with gzip.open(P/'proxy_query_receipts.jsonl.gz','rt') as f:rs=[json.loads(x) for x in f]
j={(r['cell'],r['source_only']):r for r in rs if r['ok']}
assert len(rs)==2*len(ca[ca.eligible])
for cell,g in q.groupby('cell'):
 for kind,col in [(False,'total_records'),(True,'nocturna_records')]:
  r=j[cell,kind];assert int(g[col].sum())==r['total']
  assert {str(k):v for k,v in zip(g.taxonID,g[col]) if v>0}==r['counts']
assert (q.total_records-q.nocturna_records==q.independent_records).all()
assert q.independent_records.ge(0).all()
print('PASS',len(cand),'candidates',len(hp),'held positive predictions',n,'macro held predictions',receipt['distinct_events'],'catch events',len(rs),'proxy facet receipts')
