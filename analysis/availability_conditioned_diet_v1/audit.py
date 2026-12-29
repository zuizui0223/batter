from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,gzip
P=Path(__file__).parent
S=pd.read_csv(P/'case_scores.csv.gz');C=pd.read_csv(P/'cases.csv');A=pd.read_csv(P/'optimizer_audit.csv');N=pd.read_csv(P/'country_counts.csv')
r=json.loads((P/'country_receipts.json').read_text())
assert len(r)==9 and len(N)==9*143 and N.records.sum()==sum(x['total'] for x in r)
assert not S.duplicated(['split','case','arm']).any()
assert S.groupby(['split','case']).arm.nunique().eq(10).all()
assert S.groupby('split').case.nunique().eq(len(C)).all()
assert A.max_gradient.max()<1e-4
assert pd.read_csv(P/'excluded_folds.csv').empty
for x in A.itertuples():
 if x.split=='joint':
  g,c=x.held.split('|');tr=C.genus.ne(g)&C.country.ne(c);te=C.genus.eq(g)&C.country.eq(c)
 elif x.split=='genus':tr=C.genus.ne(x.held);te=~tr
 else:tr=C.country.ne(x.held);te=~tr
 assert tr.sum()==x.training_cases and te.sum()==x.test_cases
 assert C.loc[tr,'bat'].nunique()==x.training_bats
g=[]
for split,s in S.groupby('split'):
 t=s.pivot(index=['case','bat','genus','country'],columns='arm',values='logloss').reset_index()
 for base,alt in [('generic','generic_avail'),('generic_avail','traits_avail'),('generic_avail','dIII_avail'),('generic_avail','dV_avail'),('mass_avail','dIII_avail'),('mass_avail','dV_avail')]:
  t['gain']=t[base]-t[alt];cg=t.groupby(['country','bat']).gain.mean().groupby('country').mean();gg=t.groupby(['genus','bat']).gain.mean().groupby('genus').mean()
  for k,v in cg.items():g.append([split,base,alt,'country',k,v])
  for k,v in gg.items():g.append([split,base,alt,'genus',k,v])
pd.DataFrame(g,columns=['split','base','added','unit','group','gain']).to_csv(P/'group_gains.csv',index=False)
M=pd.read_csv(P/'macro_predictions.csv.gz')
assert M.groupby(['panel','bat','cell']).arm.nunique().eq(7).all()
assert M.bat.nunique()==16 and M.cell.nunique()==280 and M.panel.nunique()==4
assert not M.duplicated(['panel','bat','cell','arm']).any()
assert M.p.between(0,1).all()
assert M.groupby(['panel','bat','cell']).y.nunique().eq(1).all()
print('PASS',len(S),'diet model/case predictions;',len(M),'macro predictions;',len(C),'cases;',len(A),'optimizer fits; max gradient',A.max_gradient.max(),'; 9 country facet reconciliations.')
