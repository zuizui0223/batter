"""python3 sorting.py > results/sorting.txt : after T1. How much of a species' height does it carry between forests, against the largest shift that similar neighbours could cause? Exploratory."""
import numpy as np,pandas as pd
d=pd.read_csv('inputs/panels_pr199.csv'); gd=pd.read_csv('inputs/guild_pr200.csv').set_index('accepted_key').foraging_group; d['guild']=d.bat.map(gd).fillna('none'); d['panel']=d.forest+'|'+d.method; d['y']=d.upper_share; r=np.random.default_rng(5)
# 1 the same species in other groups of forests
d['yc']=d.y-d.groupby('panel').y.transform('mean'); d['xc']=d.ratio-d.groupby('panel').ratio.transform('mean')
def elsewhere(d):
    """species effect from a two-way additive fit to the other groups"""
    out=np.full(len(d),np.nan)
    for c in d.cluster.unique():
        tr=d[d.cluster!=c]; sp=pd.Index(tr.bat.unique()); pn=pd.Index(tr.panel.unique()); A=np.zeros((len(tr),len(sp)+len(pn))); A[np.arange(len(tr)),sp.get_indexer(tr.bat)]=1; A[np.arange(len(tr)),len(sp)+pn.get_indexer(tr.panel)]=1
        lam=np.diag(np.r_[np.full(len(sp),1.),np.full(len(pn),1e-6)]); b=np.linalg.solve(A.T@A+lam,A.T@tr.y.values)[:len(sp)]; k=np.where(d.cluster==c)[0]; i=sp.get_indexer(d.bat.values[k]); ok=i>=0; out[k[ok]]=b[i[ok]]
    return out
d['h']=elsewhere(d); q=d.dropna(subset=['h']).copy(); q=q[q.groupby('panel').bat.transform('size')>=3]; q['hc']=q.h-q.groupby('panel').h.transform('mean'); q['yc']=q.y-q.groupby('panel').y.transform('mean'); q['w']=1/(q.groupby('cluster').panel.transform('nunique')*q.groupby('panel').bat.transform('size'))
def r2(q,c,y='yc'): b=(q.w*q[c]*q[y]).sum()/(q.w*q[c]**2).sum(); cc=(q.w*q[c]*q[y]).sum()/np.sqrt((q.w*q[c]**2).sum()*(q.w*q[y]**2).sum()); return b,cc
cl=q.cluster.unique()
def boot(f,B=2000):
    z=[]
    for _ in range(B): z.append(f(pd.concat([q[q.cluster==c] for c in r.choice(cl,len(cl))])))
    return np.percentile(z,[2.5,97.5])
b,cc=r2(q,'hc'); print('height elsewhere -> height here, within survey: r %.2f [%.2f, %.2f], slope %.2f, %d species %d records %d groups'%(cc,*boot(lambda q:r2(q,'hc')[1]),b,q.bat.nunique(),len(q),len(cl)))
q['xc']=q.ratio-q.groupby('panel').ratio.transform('mean'); b,cc=r2(q,'xc'); sx=np.sqrt((q.w*q.xc**2).sum()/q.w.sum()); ci=boot(lambda q:r2(q,'xc')[0]); print('finger ratio: %.1f points per within-survey SD [%.1f, %.1f], r %.2f'%(100*b*sx,*(100*sx*ci),cc))
# 2 order of pairs met in two or more groups
P=[]
for p,h in d.groupby('panel'):
    for i in range(len(h)):
        for j in range(i+1,len(h)):
            a,b_=h.iloc[i],h.iloc[j]; a,b_=(a,b_) if a.bat<b_.bat else (b_,a); P.append((a.bat+'|'+b_.bat,h.cluster.iloc[0],np.sign(a.y-b_.y),a.guild==b_.guild,np.sign(a.ratio-b_.ratio)))
P=pd.DataFrame(P,columns='pair cluster s same f'.split()); P=P[P.s!=0]
for lab,H in(('all pairs',P),('same guild',P[P.same]),('different guild',P[~P.same])):
    A=[]
    for k,h in H.groupby('pair'):
        m=h.groupby('cluster').s.mean(); m=m[m!=0]; n=len(m)
        if n>1: s=np.sign(m.values); A.append(((s[:,None]==s[None]).sum()-n)/(n*(n-1)))
    print(f'{lab}: the same species is on top in both forests {100*np.mean(A):.0f}% of the time, {len(A)} pairs')
# 3 the largest push that fits the data, on the same scale
t=pd.read_csv('results/tests.csv').set_index('test').loc['T1 height, finger ratio']; print('one very similar neighbour: %+.1f points [%+.1f, %+.1f]'%(100*t.beta,100*t.lo,100*t.hi))
