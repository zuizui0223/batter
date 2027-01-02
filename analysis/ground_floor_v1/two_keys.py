"""python3 two_keys.py > results/two_keys.txt : hand shape alone, sonar alone, both (exploratory, after run.py)"""
import os,numpy as np,pandas as pd; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); rng=np.random.default_rng(7)
T='../../database/tables/'; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); D=pd.read_csv('results/rows.csv'); add=pd.read_csv('../macro_vertical_food_v1/results/bats_only_species_added.csv').set_index('consumer'); S=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family
fing=np.log(t.digit3_over_digit5); fing=fing.combine_first(add.finger); G=lambda k:k.split('_')[0]
def r2(X,y): X=np.c_[np.ones(len(y)),X]; b=np.linalg.lstsq(X,y,rcond=None)[0]; return 1-((y-X@b)**2).sum()/((y-y.mean())**2).sum()
def cv(X,y,g):
    X=np.c_[np.ones(len(y)),X]; p=np.empty(len(y)); m=np.empty(len(y))
    for k in np.unique(g): te=g==k; p[te]=X[te]@np.linalg.lstsq(X[~te],y[~te],rcond=None)[0]; m[te]=y[~te].mean()
    return 1-((y-p)**2).sum()/((y-m)**2).sum()
from scipy.stats import spearmanr
def rep(M,y,lab):
    M=M.dropna(subset=['finger',y]); g=M.genus.values; Y=M[y].values.astype(float); f,o=M.finger.values,M.nosonar.values
    print(f'\n## {lab}: {len(M)} species, {int(o.sum())} without sonar; finger against height, all mixed: rho {spearmanr(f,Y)[0]:+.2f} P {spearmanr(f,Y)[1]:.2f}')
    for n,X in(('hand only',np.c_[f]),('sonar only',np.c_[o]),('hand + sonar',np.c_[f,o]),('hand x sonar',np.c_[f,o,f*o])): print(f'  {n:14s} R2 {r2(X,Y):.3f}  genus held out {cv(X,Y,g):+.3f}')
    d=[]
    for _ in range(4000):
        k=np.concatenate([np.where(g==c)[0] for c in rng.choice(np.unique(g),len(np.unique(g)))]); 
        if len(set(o[k]))<2: continue
        a=[r2(X[k],Y[k]) for X in(np.c_[f],np.c_[o],np.c_[f,o])]; d.append((a[2],a[2]-max(a[0],a[1]),a[2]-a[0]-a[1]))
    d=np.array(d); print('  both R2 [%.2f,%.2f]; more than the better single key by [%.2f,%.2f]; more than the sum of the two by [%.2f,%.2f]'%tuple(np.percentile(d,[2.5,97.5],axis=0).T.ravel()))
P=D[D.plant&(D.n>=3)].groupby('key').up.mean().rename('up').reset_index(); P['finger']=P.key.map(fing); P['nosonar']=(P.key.map(S)=='Pteropodidae').astype(float); P['genus']=P.key.map(G); rep(P,'up','net height, plant-eaters')
F=add.reset_index().rename(columns={'consumer':'key'}); F['nosonar']=(F.family=='Pteropodidae').astype(float); F['genus']=F.key.map(G); rep(F,'value','height of food plants')
A=D[D.n>=3].groupby('key').agg(up=('up','mean'),plant=('plant','max')).reset_index(); A['finger']=A.key.map(fing); A['nosonar']=(A.key.map(S)=='Pteropodidae').astype(float); A['genus']=A.key.map(G); rep(A,'up','net height, every bat in the nets')
m=A.dropna(subset=['finger']).copy(); ow=set(D[D.world=='Old'].key); w=m[(m.nosonar==0)&~m.key.isin(ow)]; b=np.polyfit(w.finger,w.up,1); e=m[m.key.isin(ow)].copy(); e['pred']=np.polyval(b,e.finger); print('\nline from echolocating New World bats, applied to Old World bats'); print(e.assign(err=e.up-e.pred).groupby('nosonar')[['up','pred','err']].agg(['mean','count']).round(2).to_string()); print(e[e.nosonar==0][['key','up','pred']].round(2).to_string())
# pooled captures in the same nets
L=pd.read_csv(T+'layer_records.csv.gz',low_memory=False); use={'A:Henry2004_Tai':'Tai','A:capture_Makiling':'Makiling','A:capture_Palanan':'Palanan','A:Alviola1999_Sibulan':'Sibulan','B:francis_Kuala_Lompat':'Kuala Lompat','B:francis_Sepilok':'Sepilok','B:tanshi2021_effort':'Afi','Bb:mulanje_fruit':'Mulanje','Bb:simandou_bounds':'Simandou','C:pounsin_Hulu_Terengganu':'Hulu Terengganu'}
q=L[L.source_id.isin(use)&L['count'].notna()].copy(); q['forest']=q.source_id.map(use); q['side']=q.layer.map({'lower':'lo','ground':'lo','upper':'up','subcanopy':'up','canopy':'up','S1':'lo','S2':'up','S3':'up'}); q['fam']=q.accepted_key.map(S); q=q.dropna(subset=['side','fam']); q['g']=np.where(q.fam=='Pteropodidae','fruit bats','echolocators'); print('\n',q.pivot_table(index='forest',columns=['g','side'],values='count',aggfunc='sum',fill_value=0).to_string())

print("\n== hand once sonar is known; same nets")
P=D[D.plant&(D.n>=3)].groupby('key').up.mean().rename('up').reset_index(); F=add.reset_index().rename(columns={'consumer':'key'})
import io,contextlib; W=os.path.join(HERE,'../trait_niche_map_v1')
cur=os.getcwd(); os.chdir(W); g0={'__name__':'x','__file__':W+'/run.py'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open('run.py').read(),W+'/run.py','exec'),g0)
os.chdir(cur); cm,back=g0['cm'],g0['back']
for lab,M,y in(('net height',P,'up'),('food plant height',F,'value')):
    M=M.assign(finger=M.key.map(fing),ns=(M.key.map(S)=='Pteropodidae').astype(float)).dropna(subset=['finger',y]); f,o,Y=M.finger.values.astype(float),M.ns.values,M[y].values.astype(float); n=len(M)
    C=np.c_[np.ones(n),o]; H=np.eye(n)-C@np.linalg.pinv(C); a,b=H@f,H@Y; ob=(a@b)/np.sqrt((a@a)*(b@b)); gain=ob**2*(b@b)/((Y-Y.mean())**2).sum()
    idx=[np.where(o==v)[0] for v in(0,1)]; z=[]
    for _ in range(9999):
        p=f.copy()
        for k in idx: p[k]=f[rng.permutation(k)]
        q=H@p; z.append((q@b)/np.sqrt((q@q)*(b@b)))
    L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in M.key],dtype=object))+1e-6*np.eye(n)); B=rng.standard_normal((9999,n))@L.T; q=B@H; zt=(q@b)/np.sqrt((q*q).sum(1)*(b@b)); pv=lambda z:(1+(np.abs(z)>=abs(ob)-1e-12).sum())/10000
    print(lab,'n',n,'hand given sonar: partial r %.2f, adds %.0f%% of variance, P shuffle %.4f, P tree %.4f'%(ob,100*gain,pv(np.array(z)),pv(zt)))
    for v,nm in((0,'sonar'),(1,'no sonar')): k=o==v; print('   ',nm,'slope per 0.1 in ln ratio %.3f, r %.2f n %d'%(0.1*np.polyfit(f[k],Y[k],1)[0],np.corrcoef(f[k],Y[k])[0,1],k.sum()))
# same nets, pooled captures: exact stratified test
T_={'Afi':(15,2,1,59),'Hulu Terengganu':(68,1,28,3),'Makiling':(9,65,3,1248),'Sibulan':(5,0,32,62),'Simandou':(37,13,74.5,68.5)}
num=den=0
for k,(a,b,c,d) in T_.items(): N=a+b+c+d; num+=a*d/N; den+=b*c/N; print('%-16s echolocators in the upper nets %3.0f%%, fruit bats %3.0f%%'%(k,100*b/(a+b),100*d/(c+d)))
print('Mantel-Haenszel odds ratio %.1f'%(num/den)); r=[]
for f in T_:
    A=[v for k,v in T_.items() if k!=f]; r.append(sum(a*d/(a+b+c+d) for a,b,c,d in A)/sum(b*c/(a+b+c+d) for a,b,c,d in A))
print('leave one forest out %.1f..%.1f'%(min(r),max(r)))
