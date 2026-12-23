from coherence import *
from scipy.special import logit
from scipy.optimize import least_squares
d=data('matched')
h=pd.read_csv('../seven/held.csv').query('model=="joint"')
out=[]
for f,v in d.groupby('f'):
 tr=d[d.f!=f].drop_duplicates('s')
 for p,t in v.groupby('p'):
  if len(t)<4:continue
  x=logit(t.s.map(h[(h.f==f)&(h.p==p)].set_index('key').pred).clip(.025,.975).values)
  y=t.q.values
  for axis in ['shift','band','digit']:
   X=np.ones((len(t),1))
   if axis!='shift':X=np.column_stack([X,(t[axis]-tr[axis].mean())/tr[axis].std()])
   for i,j in it.combinations(range(len(t)),2):
    ix=[i,j];keep=np.ones(len(t),bool);keep[ix]=False
    def residual(b):return np.r_[(expit(x+X@b)-y)[keep],np.sqrt(.1)*b]
    fit=least_squares(residual,np.zeros(X.shape[1]))
    assert fit.success
    q=expit(x+X@fit.x)[ix]
    out.append([f,p,axis,abs(abs(q[0]-q[1])-abs(y[i]-y[j])),abs(q-y[ix]).mean()])
a=pd.DataFrame(out,columns='f p axis gap_mae q_mae'.split()).groupby(['f','p','axis']).mean().groupby(level=[0,2]).mean()
a.to_csv('axes.csv')
print(a.groupby(level=1).mean(),a.unstack())
