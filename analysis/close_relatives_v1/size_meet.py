"""python3 size_meet.py > results/size_meet.txt : checks of the one clear signal in why.py part 3 (sisters that overlap more differ more in forearm)"""
import os,io,contextlib,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); src=open('why.py').read(); ns=dict(__file__=os.path.abspath('why.py')); 
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index("print('\\n## 1 MAIN")],ns)
s,D,RG,rankdata,dif=ns['s'],ns['D'],ns['RG'],ns['rankdata'],ns['dif']; rng=np.random.default_rng(5); NB=9999
s['rs']=[min(len(RG[a]),len(RG[b])) for a,b in zip(s.a,s.b)]; s['rl']=[max(len(RG[a]),len(RG[b])) for a,b in zip(s.a,s.b)]; m=D['forearm_mm'].median(axis=1); s['size']=[np.nanmean([m.get(a,np.nan),m.get(b,np.nan)]) for a,b in zip(s.a,s.b)]
def pr(q,y,cov,lab):
    q=q.dropna(subset=[y]+cov); vc=q.family.value_counts(); X=np.column_stack([np.ones(len(q))]+[rankdata(q[c]) for c in cov]+[(q.family==f).values.astype(float) for f in vc.index[vc>=8]]); H=lambda v:v-X@np.linalg.lstsq(X,v,rcond=None)[0]; a,b=H(rankdata(q[y])),H(rankdata(q.o)); o=np.corrcoef(a,b)[0,1]; z=np.array([np.corrcoef(a,rng.permutation(b))[0,1] for _ in range(NB)]); print('%-44s n %3d rho %+.2f P %.3f'%(lab,len(q),o,(1+(np.abs(z)>=abs(o)).sum())/(NB+1)))
for y in('forearm_mm','mass_g'):
    print('\n##',y); pr(s,y,['age_ma'],'as in why.py'); pr(s,y,['age_ma','rs','rl'],'+ range sizes'); pr(s,y,['age_ma','rs','rl','size'],'+ range sizes, body size'); 
    for f in s.family.value_counts().index[:6]: pr(s[s.family!=f],y,['age_ma'],'without '+f)
    for src_ in D[y].columns:
        p=D[y][src_].dropna()
        if p.index.isin(set(s.a)|set(s.b)).sum()<160: continue
        s['one']=[abs(p.get(a,np.nan)-p.get(b,np.nan)) for a,b in zip(s.a,s.b)]; pr(s,'one',['age_ma'],src_[:42])
    pr(s[s.o>0],y,['age_ma'],'only pairs that overlap at all'); g=pd.cut(s.o,[-1,0,.25,.5,1.01],labels=['none','<1/4','1/4-1/2','>1/2']); print(s.groupby(g,observed=True)[y].agg(['median','mean','size','count']).round(3).to_string())
    print('pairs with over 10%% difference: %s'%{k:'%d/%d'%((v.dropna()>.1).sum(),v.notna().sum()) for k,v in s.groupby(g,observed=True)[y]})
print('\noverlap classes',g.value_counts().to_dict()); y=s[s.age_ma<1]; print('under 1 Ma: n %d, mass difference median %.0f%%, forearm %.0f%%'%(len(y),100*(np.exp(y.mass_g.median())-1),100*(np.exp(y.forearm_mm.median())-1)))
o=pd.read_csv('results/coliving_pairs.csv'); print(o[(o.fam=='Rhinolophidae')].to_string())
