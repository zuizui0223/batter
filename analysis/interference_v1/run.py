"""python3 run.py > results/log.txt : see PLAN.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); from scipy.stats import rankdata; T='../../database/tables/'; rng=np.random.default_rng(17); NB=9999; pd.set_option('display.width',200); G=lambda k:k.split('_')[0]
pk=np.log(pd.read_csv(T+'traits.csv.gz').set_index('accepted_key').peak_frequency_khz)
e=pd.read_csv(T+'acoustic_events.csv.gz',low_memory=False); e=e[e.accepted_key.notna()&e.time.notna()&e.dataset.isin(['Cansiglio','SAFE Borneo'])].copy(); C=e.dataset=='Cansiglio'; sec=pd.to_timedelta(e.time.astype(str).str.slice(0,8)).dt.total_seconds(); d=pd.to_datetime(e.date.where(~C),format='%Y-%m-%d',errors='coerce').fillna(pd.to_datetime(e.date.where(C),format='%d/%m/%Y',errors='coerce')); e['t']=sec+np.where(C,12*3600,0)+d.sub(pd.Timestamp('2000-01-01')).dt.days*86400.; e['night']=np.floor((e.t-43200)/86400) # Cansiglio clock is moved back 12 h
e['unit']=e.dataset+'|'+e.site+'|'+e.night.astype(int).astype(str); f=pd.read_csv(T+'feeding_passes.csv.gz',low_memory=False); f=f[(f.landscape=='Nouragues')].drop_duplicates(['site','layer','file','species']); f['accepted_key']=f.accepted_key.fillna(f.name.where(f.name.isin(pk.index)) if 'name' in f else np.nan); f=f[f.accepted_key.notna()]; s=f.file.str.extract(r'(\d{8})_(\d{6})'); f['t']=(pd.to_datetime(s[0]+s[1],format='%Y%m%d%H%M%S')-pd.Timestamp('2000-01-01')).dt.total_seconds(); f['dataset']='Nouragues'; f['unit']='N|'+f.site+'|'+f.layer+'|'+f.night.astype(str)
A=pd.concat([e[['dataset','unit','accepted_key','t','freq_mean_khz']],f[['dataset','unit','accepted_key','t']]],ignore_index=True).drop_duplicates(['unit','accepted_key','t']); print(A.groupby('dataset').agg(records=('t','size'),units=('unit','nunique'),species=('accepted_key','nunique')).to_string())
def pairs(lo,hi,J):
    O={}
    for (ds,u),h in A.groupby(['dataset','unit']):
        g={k:np.sort(x.t.values) for k,x in h.groupby('accepted_key')}; k=sorted(g)
        for i,a in enumerate(k):
            for b in k[i+1:]:
                x,y=g[a],g[b]; L=np.searchsorted(y,x-J-hi); R=np.searchsorted(y,x+J+hi,side='right'); n=R-L
                if n.sum()==0: continue
                D=np.abs(y[np.repeat(L,n)+np.arange(n.sum())-np.repeat(np.cumsum(n)-n,n)]-np.repeat(x,n)); obs=((D>=lo)&(D<=hi)).sum(); w=lambda c0,c1:np.clip(np.minimum(D+J,c1)-np.maximum(D-J,c0),0,None)/(2*J); ex=(w(lo,hi)+w(-hi,-lo)).sum(); q=O.setdefault((ds,a,b),[0,0.,0]); q[0]+=obs; q[1]+=ex; q[2]+=1
    P=pd.DataFrame([(*k,*v) for k,v in O.items()],columns='data a b obs exp units'.split()); P=P[P.exp>=20].copy(); P['r']=np.log((P.obs+.5)/(P.exp+.5)); P['df']=(P.a.map(pk)-P.b.map(pk)).abs(); P['same']=P.a.map(G)==P.b.map(G); return P
def test(P,lab,nb=NB):
    L=[]
    for ds,q in P.dropna(subset=['df']).groupby('data'):
        if len(q)<4: continue
        sp=sorted(set(q.a)|set(q.b)); ix={s:i for i,s in enumerate(sp)}; y=rankdata(q.r); y=(y-y.mean())/np.sqrt(((y-y.mean())**2).sum()); L.append((ds,q.a.map(ix).values,q.b.map(ix).values,pk[sp].values,y))
    def st(p):
        o=[]
        for ds,i,j,v,y in L: v=v[rng.permutation(len(v))] if p else v; x=rankdata(np.abs(v[i]-v[j])); x=x-x.mean(); o.append(x@y/np.sqrt(x@x))
        return o
    w=np.array([len(x[4]) for x in L]); o=st(0); m=np.average(o,weights=w); Z=np.array([np.average(st(1),weights=w) for _ in range(nb)]); p=(1+(np.abs(Z-Z.mean())>=abs(m-Z.mean())).sum())/(nb+1); print('%-34s rho %+.2f P %.4f  %s'%(lab,m,p,{x[0]:(round(a,2),len(x[4])) for x,a in zip(L,o)})); return p
P=pairs(15,60,600); P.to_csv('results/pairs.csv',index=False); print('\npairs of species with 20+ expected meetings: %d'%len(P)); print('\n## MAIN 1 closer in pitch, fewer meetings (positive = interference)'); p1=test(P,'15-60 s, +-10 min')
print('\nhow often two species appear 15-60 s apart against the slow rhythm (1 = as expected):'); g=lambda q:'%.2f (n %d)'%(np.exp(q.r.mean()),len(q)); 
for ds,q in P.groupby('data'): print('%-14s all %s, below 1 in %d; pitch within 15%% %s, further %s; same genus %s, other genus %s'%(ds,g(q),(q.r<0).sum(),g(q[q.df<.15]),g(q[q.df>=.15]),g(q[q.same]),g(q[~q.same])))
print('\nchecks'); test(pairs(15,120,600),'15-120 s',1999); test(pairs(15,60,300),'+-5 min',1999); test(pairs(15,60,1200),'+-20 min',1999); test(P[~P.same],'different genus only',1999)
print('\npairs closest in pitch'); print(P.sort_values('df')[['data','a','b','df','obs','exp','r']].head(16).round(2).to_string(index=False))
# 2 shifting the call
c=A[(A.dataset=='Cansiglio')&A.freq_mean_khz.notna()].copy(); big=c.freq_mean_khz>500; print('\npitch values in the wrong unit (over 500 kHz): %d of %d, divided by 1000'%(big.sum(),len(c))); c.loc[big,'freq_mean_khz']/=1000; c=c[c.freq_mean_khz.between(8,130)]; c['f']=np.log(c.freq_mean_khz); med=c.groupby('accepted_key').f.median(); num=c.groupby('accepted_key').size(); sp=[k for k in med.index if num[k]>=100]; c['hour']=np.floor(c.t/3600); R=[]; U={u:{k:np.sort(x.t.values) for k,x in h.groupby('accepted_key')} for u,h in c.groupby('unit')}
near=lambda y,x:np.minimum(np.abs(y[np.clip(np.searchsorted(y,x),0,len(y)-1)]-x),np.abs(y[np.clip(np.searchsorted(y,x)-1,0,len(y)-1)]-x))
for a in sp:
    q=c[c.accepted_key==a]; lo,hi=q.f.quantile([.01,.99]); q=q[q.f.between(lo,hi)]
    for b in sp:
        if a==b or abs(med[a]-med[b])>.15: continue
        dist=np.concatenate([near(U[u][b],h.t.values) if b in U[u] else np.full(len(h),1e9) for u,h in q.groupby('unit')]); h=pd.concat([h for _,h in q.groupby('unit')]).assign(d=dist); h=h[(h.d<=60)|(h.d>300)].assign(on=lambda x:x.d<=60); k=h.groupby(['unit','hour']).on.transform('mean'); h=h[(k>0)&(k<1)]
        if h.on.sum()<20: continue
        m=h.groupby(['unit','hour','on']).f.mean().unstack(); n=h.groupby(['unit','hour','on']).size().unstack(); w=n[True]*n[False]/(n[True]+n[False]); s=np.sign(med[a]-med[b]); R.append((a,b,100*(med[a]-med[b]),int(n[True].sum()),100*s*np.average(m[True]-m[False],weights=w)))
R=pd.DataFrame(R,columns='focal other apart_pct near away_pct'.split()); R.to_csv('results/shift.csv',index=False); print('\n## MAIN 2 call moved away from the other species when it is near (positive = interference)'); R['pair']=['|'.join(sorted(x)) for x in zip(R.focal,R.other)]; v=R.groupby('pair').away_pct.mean().values; Z=(v*rng.choice([-1,1],(NB,len(v)))).mean(1); p2=(1+(np.abs(Z)>=abs(v.mean())-1e-12).sum())/(NB+1); print('pairs %d, mean shift away %+.2f%% of pitch, away in %d of %d, P %.4f'%(len(v),v.mean(),(v>0).sum(),len(v),p2)); print(R.drop(columns='pair').round(2).to_string(index=False)); a,b=sorted((p1,p2)); print('\nHolm: time %.4f, pitch %.4f'%tuple(min(1,2*a) if p==a else min(1,max(2*a,b)) for p in(p1,p2)))
