from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent
m=pd.read_csv(P/'montana_samples.csv');assert len(m)==156 and m.primary.sum()==124 and m.sid.is_unique and m.bat.nunique()==7
d=pd.read_csv(P/'china_links.csv');assert len(d)==1588 and d.bat.nunique()==4 and d.foo.gt(0).all()
g=pd.read_csv(P/'gbif_receipts.csv');assert g.cell.nunique()==len(g)==41 and g.allbat.sum()==5978 and (g.faceted_records<=g.allbat).all()
a=pd.read_csv(P/'diet_portfolio_predictions.csv.gz');k=['source','cluster','bat','ridge','model'];assert np.allclose(a.groupby(k).p.sum(),1) and np.allclose(a.groupby(k).y.sum(),1)
a['loss']=-a.y*np.log(a.p);s=a.groupby(k).loss.sum().sort_index()
r=pd.read_csv(P/'diet_case_scores.csv').query("source!='BatPest'").set_index(k).loss.sort_index()
assert r.index.equals(s.index) and np.allclose(s,r)
def verify(file,summary,key,unit,subgroup):
 a=pd.read_csv(P/file);assert not a.duplicated(key+unit).any()
 p=a.p.clip(1e-9,1-1e-9);assert a.p.between(0,1,inclusive='both').all()
 assert np.allclose(a.loss,-a.y*np.log(p)-(1-a.y)*np.log1p(-p))
 k=key+subgroup;s=a.groupby(k).loss.mean().groupby(key).mean().sort_index()
 r=pd.read_csv(P/summary).set_index(key).loss.sort_index();assert s.index.equals(r.index) and np.allclose(s,r)
 group=[i for i in key if i!='model']+unit;assert a.groupby(group).model.nunique().nunique()==1
 return len(a)
ni=verify('italy_predictions.csv.gz','italy_scores.csv',['cohort','ridge','model'],['plot','bat'],['bat'])
nf=verify('finland_predictions.csv.gz','finland_scores.csv',['panel','ridge','model'],['cell','bat'],['bat'])
nc=verify('cross_forest_predictions.csv.gz','cross_forest_scores.csv',['held_landscape','ridge','model'],['unit','group'],['group'])
v=pd.read_csv(P/'voucher_support.csv');assert len(v)==124 and v.candidate_hits.sum()==200 and v.all_asv.sum()==472
p=pd.read_csv(P/'cross_forest_cases.csv');assert len(p)==300 and p.landscape.nunique()==2
print('PASS; saved predictions:',ni,'Italy;',nf,'Finland;',nc,'cross-forest;',len(a),'external order probabilities.')
