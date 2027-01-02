"""python3 run.py > results/log.txt : on which axis do close relatives at the same place separate? See PLAN.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); from scipy.stats import spearmanr; T='../../database/tables/'; rng=np.random.default_rng(21); NB=9999; pd.set_option('display.width',220); pd.set_option('display.max_rows',200)
s=pd.read_csv(T+'sister_species.csv.gz'); z=s.shared_cells==0; print('## sister species: %d pairs; no shared area %d (%.0f%%); median share of range in common %.2f'%(len(s),z.sum(),100*z.mean(),s.jaccard.median())); j_=s.dropna(subset=['age_ma','jaccard']); r=spearmanr(j_.age_ma,j_.jaccard); print('age against range overlap rho %.2f P %.4f; median age without overlap %.1f Ma, with %.1f Ma'%(*r,s[z].age_ma.median(),s[~z].age_ma.median()))
s['ageq']=pd.qcut(s.age_ma,4); print(s.groupby('ageq',observed=True).agg(pairs=('jaccard','size'),no_overlap=('shared_cells',lambda v:(v==0).mean()),median_overlap=('jaccard','median')).round(2).to_string())
e=pd.read_csv(T+'acoustic_events.csv.gz',low_memory=False); e=e[e.accepted_key.notna()&e.time.notna()&~e.dataset.str.startswith('Sumatra')].copy()
loc={'Cansiglio':(46.07,12.40,2),'German wildflower fields':(52.0,11.0,2),'SAFE Borneo':(4.70,117.60,8)}
def sunset(d,lat,lon,tz):
    n=d.dt.dayofyear.values; g=2*np.pi/365*(n-1+.75); eq=229.18*(.000075+.001868*np.cos(g)-.032077*np.sin(g)-.014615*np.cos(2*g)-.040849*np.sin(2*g)); de=.006918-.399912*np.cos(g)+.070257*np.sin(g)-.006758*np.cos(2*g)+.000907*np.sin(2*g)-.002697*np.cos(3*g)+.00148*np.sin(3*g); la=np.radians(lat); ha=np.degrees(np.arccos(np.clip(np.cos(np.radians(90.833))/(np.cos(la)*np.cos(de))-np.tan(la)*np.tan(de),-1,1))); return (720-4*(lon-ha)-eq)/60+tz
e['h']=np.nan; e['d']=pd.NaT; C=e.dataset=='Cansiglio'; G=e.dataset.str.startswith('German'); S=~C&~G # Cansiglio: clock and date moved back 12 h (one date per night); Germany: only entries that are a clock time
hm=lambda v,r:v.astype(str).str.extract(r).astype(float).pipe(lambda x:x[0]+x[1]/60)
x=hm(e.time[C],r'^(\d{2}):(\d{2})')+12; e.loc[C,'h']=x%24; e.loc[C,'d']=pd.to_datetime(e.date[C],format='%d/%m/%Y')+pd.to_timedelta((x>=24).astype(int),unit='D')
e.loc[G,'h']=hm(e.time[G],r'^([01]\d|2[0-3])([0-5]\d)[0-5]\d$'); e.loc[G,'d']=pd.to_datetime(e.date[G].astype(str),format='%Y%m%d',errors='coerce'); e.loc[S,'h']=hm(e.time[S],r'^(\d{2}):(\d{2})'); e.loc[S,'d']=pd.to_datetime(e.date[S],format='%Y-%m-%d',errors='coerce')
e=e.dropna(subset=['h','d']); e['nd']=e.d-pd.to_timedelta((e.h<12).astype(int),unit='D'); e['since']=np.nan
for k,(a,b,c) in loc.items(): m=e.dataset==k; e.loc[m,'since']=e.h[m]+24*(e.h[m]<12)-sunset(e.nd[m],a,b,c)
print('\nhours since sunset, 1st 50th 99th percentile:',{k:np.percentile(v.since,[1,50,99]).round(1).tolist() for k,v in e.groupby('dataset')}); e=e[(e.since>-1)&(e.since<14)]; e['slot']=np.floor(e.since*2).astype(int); e['half']=e.nd.dt.year*100+e.nd.dt.month*2+(e.nd.dt.day>15); e['gen']=e.accepted_key.str.split('_').str[0]
out=[]
def dist(q,c): # every site-night counts the same
    u=q.drop_duplicates(['accepted_key','site','nd',c]) if c=='slot' else q.drop_duplicates(['accepted_key','site','nd']); w=1/u.groupby(['accepted_key','site','nd'])[c].transform('size'); p=u.assign(w=w).pivot_table(index='accepted_key',columns=c,values='w',aggfunc='sum',fill_value=0); return p.div(p.sum(axis=1),axis=0)
for ds,q in e.groupby('dataset'):
    c=q.groupby('accepted_key').agg(n=('site','size'),nights=('nd','nunique')); k=c.index[(c.n>=30)&(c.nights>=5)]; q=q[q.accepted_key.isin(k)]; P={a:dist(q,a) for a in('slot','half','site')}; effort={a:None for a in P}
    pres=q.drop_duplicates(['accepted_key','site','nd','slot']).groupby(['site','nd','accepted_key']).slot.agg(lambda v:frozenset(v))
    for i,a in enumerate(k):
        for b in k[i+1:]:
            o=dict(data=ds,a=a,b=b,same=a.split('_')[0]==b.split('_')[0]); o.update({n:np.minimum(P[c_].loc[a],P[c_].loc[b]).sum() for c_,n in(('slot','time'),('half','season'),('site','place'))})
            A,B=pres.xs(a,level=2),pres.xs(b,level=2); j=A.index.intersection(B.index); obs=ex=0
            for t in j:
                x,y=A[t],B[t]; al=sorted(x|y); lo,hi=-2,24; L=hi-lo; obs+=len(x&y); ex+=len(x)*len(y)/max(1,(max(al)-min(al)+1)) if len(al)>0 else 0
            o.update(nights=len(j),meet=obs,expect=ex); out.append(o)
O=pd.DataFrame(out); O['ratio']=O.meet/O.expect.replace(0,np.nan); O.to_csv('results/pairs_time.csv',index=False)
def test(v,O=O):
    def stat(lab): # lab: dict data->array of genus labels by species
        d=[];w=[]
        for ds,q in O.groupby('data',sort=True):
            sp=S_[ds]; ia,ib=IX[ds]; g=lab[ds]; m=g[ia]==g[ib]; y=q[v].values; ok=np.isfinite(y); m=m&ok; 
            if m.sum()==0 or (ok&~m).sum()==0: continue
            d.append(y[m].mean()-y[ok&~m].mean()); w.append(m.sum())
        return np.average(d,weights=w),d
    S_={ds:sorted(set(q.a)|set(q.b)) for ds,q in O.groupby('data')}; IX={ds:(np.array([S_[ds].index(x) for x in q.a]),np.array([S_[ds].index(x) for x in q.b])) for ds,q in O.groupby('data')}; G={ds:np.array([x.split('_')[0] for x in S_[ds]]) for ds in S_}; o,ds_=stat(G); z=np.array([stat({k:rng.permutation(x) for k,x in G.items()})[0] for _ in range(NB)]); return o,ds_,(1+(np.abs(z-z.mean())>=abs(o-z.mean())-1e-12).sum())/(NB+1)
print('\n## same genus against different genera, same survey'); print(O.groupby(['data','same'])[['time','season','place','ratio']].mean().round(2).join(O.groupby(['data','same']).size().rename('pairs')).to_string())
R=[(v,*test(v)) for v in('time','season','place','ratio')]; p=sorted((r[3],r[0]) for r in R[:3]); H={}; m=0
for i,(x,n) in enumerate(p): m=max(m,min(1,x*(3-i))); H[n]=m
for v,o,d,x in R: print('%-7s same minus different %+.3f (by survey %s) P %.4f%s'%(v,o,np.round(d,2).tolist(),x,'  Holm %.4f'%H[v] if v in H else ''))
print('\n## the pairs themselves'); print(O[O.same].sort_values(['data','time'])[['data','a','b','time','season','place','ratio','nights']].round(2).to_string(index=False))
