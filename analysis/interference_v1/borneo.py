"""python3 borneo.py > results/borneo.txt : the low values in Borneo, pair by pair (looked at after run.py)"""
import os,io,contextlib; os.chdir(os.path.dirname(os.path.abspath(__file__))); src=open('run.py').read(); ns={'__file__':os.path.abspath('run.py')}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index("P=pairs(15,60,600)")],ns)
import numpy as np,pandas as pd; A,pairs=ns['A'],ns['pairs']; P=pd.read_csv('results/pairs.csv'); q=P[P.data=='SAFE Borneo'].sort_values('r'); print(q.assign(ratio=np.exp(q.r))[['a','b','units','obs','exp','ratio','df']].round(2).to_string(index=False)); S=A[A.dataset=='SAFE Borneo']; print('\nrecords',S.accepted_key.value_counts().to_dict())
def unit(a,b,lo=15,hi=60,J=600):
    R=[]
    for u,h in S.groupby('unit'):
        x=np.sort(h.t[h.accepted_key==a].values); y=np.sort(h.t[h.accepted_key==b].values)
        if not len(x) or not len(y): continue
        D=np.abs(x[:,None]-y[None]); ob=((D>=lo)&(D<=hi)).sum(); w=lambda c0,c1:np.clip(np.minimum(D+J,c1)-np.maximum(D-J,c0),0,None)/(2*J); ex=(w(lo,hi)+w(-hi,-lo)).sum()
        if ex>0: R.append((u,len(x),len(y),ob,ex))
    return pd.DataFrame(R,columns='unit na nb obs exp'.split())
for a,b in(('hipposideros_diadema','rhinolophus_trifoliatus'),('hipposideros_galeritus','rhinolophus_trifoliatus'),('hipposideros_galeritus','rhinolophus_sedulus'),('hipposideros_diadema','rhinolophus_sedulus')):
    r=unit(a,b); t=r.sort_values('exp',ascending=False); e=r[r.exp>=2]; print('\n%s x %s: nights with both %d; expected 2+ in %d, fewer than expected in %d; largest three nights hold %.0f%% of what is expected'%(a,b,len(r),len(e),(e.obs<e.exp).sum(),100*t.exp.head(3).sum()/r.exp.sum())); print(t.head(5).round(1).to_string(index=False)); print('  by gap: '+', '.join('%d-%d s %.2f'%(lo,hi,(lambda z:z.obs.sum()/z.exp.sum())(unit(a,b,lo,hi))) for lo,hi in((2,15),(15,60),(60,180),(180,400))))
