"""python3 birds.py : bats against birds, New World against Old World (AMENDMENT.md)"""
import pandas as pd,numpy as np; pd.set_option('display.width',250)
b=pd.read_csv('inputs/stature_bats_178.csv.gz').assign(group='bat'); b['world']=b.region.map({'New':'New','Old':'Old'}); a=pd.read_csv('inputs/stature_birds_bats_180.csv.gz'); a=a[a.consumer_group=='bird'].assign(group='bird'); a['world']=a.region.map({'Neotropic':'New','Nearctic':'New','Afrotropic':'Old','Indomalayan':'Old','Australasia':'Old','Oceania':'Old'}); X=pd.concat([b,a],ignore_index=True).dropna(subset=['value','world']); X['study']=X.study.astype(str); T10=np.log(10)
def table(d):
    s=d.groupby(['group','world','consumer']).value.mean().reset_index(); return s
def stats(s):
    o={}
    for g in('bat','bird'):
        for w in('New','Old'): v=s[(s.group==g)&(s.world==w)].value.values; o[g,w]=np.array([v.mean(),np.log(v.std(ddof=1)),(v<T10).mean()]) if len(v)>2 else np.full(3,np.nan)
    b_,r_=o['bat','New']-o['bat','Old'],o['bird','New']-o['bird','Old']; return np.r_[b_,r_,b_-r_]
def fast(d,B=9999,seed=1):
    """resample studies inside group x world"""
    g=np.random.default_rng(seed); cells={}
    for (gr,w),q in d.groupby(['group','world']):
        si,_=pd.factorize(q.study); ci,_=pd.factorize(q.consumer); cells[gr,w]=(si,ci,q.value.values,si.max()+1,ci.max()+1)
    Z=np.empty((B,9))
    for i in range(B):
        o={}
        for k,(si,ci,v,ns,nc) in cells.items(): m=np.bincount(g.integers(0,ns,ns),minlength=ns)[si]; n=np.bincount(ci,m,nc); t=np.bincount(ci,m*v,nc); ok=n>0; x=t[ok]/n[ok]; o[k]=np.array([x.mean(),np.log(x.std(ddof=1)),(x<T10).mean()])
        b_,r_=o['bat','New']-o['bat','Old'],o['bird','New']-o['bird','Old']; Z[i]=np.r_[b_,r_,b_-r_]
    return Z
out=[]
for nm,d in(('all',X),('2+ plants known',X[X.known>=2]),('Neotropic only for birds',X[(X.group=='bat')|X.region.isin(['Neotropic','Afrotropic','Indomalayan','Australasia'])]),('birds without oceanic islands, 3+ plants',X[(X.known>=3)&(X.region!='Oceania')])):
    s=table(d); print('\n##',nm); q=s.groupby(['group','world']).value; print(pd.DataFrame(dict(species=q.size(),mean_m=np.exp(q.mean()),sd=q.std(),q10=np.exp(q.quantile(.1)),q50=np.exp(q.median()),q90=np.exp(q.quantile(.9)),under10=q.apply(lambda v:(v<T10).mean()),studies=d.groupby(['group','world']).study.nunique())).round(2).to_string()); o=stats(s); Z=fast(d); 
    for j,(who) in enumerate(('bats New-Old','birds New-Old','bats minus birds')):
        for k,m in enumerate(('mean (log m)','log SD','share under 10 m')): i=3*j+k; lo,hi=np.nanquantile(Z[:,i],[.025,.975]); p=2*min((1+(Z[:,i]<=0).sum()),(1+(Z[:,i]>=0).sum()))/(len(Z)+1); out.append(dict(sample=nm,contrast=who,measure=m,value=o[i],lo=lo,hi=hi,P=min(1,p)))
O=pd.DataFrame(out); print(); print(O.round(4).to_string()); O.to_csv('results/birds.csv',index=False); table(X).round(4).to_csv('results/bird_bat_species.csv',index=False)
p=O[(O['sample']=='all')&(O.contrast=='bats minus birds')].P.values; i=p.argsort(); h=np.zeros(3); m=0
for x,y in enumerate(i): m=max(m,min(1,p[y]*(3-x))); h[y]=m
print('MAIN Holm, bats minus birds: mean %.4f, spread %.4f, low plants %.4f'%tuple(h))
