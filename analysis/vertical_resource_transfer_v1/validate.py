from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).parent
e=pd.read_csv(P/'event_support.csv');assert e.groupby(['project','forest','unit','protocol']).layer.nunique().eq(2).all()
a=pd.read_csv(P/'amazon_row_audit.csv');assert len(a.query('table==2'))==18 and len(a.query('table==3'))==56
assert a.query('table==2').row_sum.sum()==38131 and a.query('table==3').row_sum.sum()==16600
assert len(a.query('not passed'))==2
u=pd.read_csv(P/'paired_family_units.csv.gz');assert len(u)==640 and u.n.ge(5).all()
w=pd.read_csv(P/'order_portfolios.csv.gz');assert w.groupby(['bat','arm']).weight.sum().sub(1).abs().lt(1e-10).all()
m=pd.read_csv(P/'macro_held_predictions.csv.gz');assert m.groupby(['split','forest','bat']).model.nunique().eq(9).all()
n=pd.read_csv(P/'nested_macro_predictions.csv.gz');assert n.groupby(['forest','bat']).arm.nunique().eq(65).all()
assert n.forest.nunique()==9 and n.bat.nunique()==28
assert n.groupby('arm').size().eq(56).all()
l=pd.read_csv(P/'local_held_predictions.csv');assert l.groupby(['plot','bat']).model.nunique().eq(15).all()
assert l["plot"].nunique()==19 and l.bat.nunique()==4
print('PASS',len(u),'family-unit pairs;',len(w),'portfolio weights;',len(m),'macro predictions;',len(n),'nested macro predictions;',len(l),'local predictions. All matched support.')
