"""python3 axes.py > results/axes.txt : same species, same genus, other genus of the family, on every axis. See PLAN2.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); T='../../database/tables/'; rng=np.random.default_rng(31); NB=4999; pd.set_option('display.width',220)
FAM=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; G=lambda k:k.split('_')[0]
def triple(name,S,rep,dist,keep=None,block=None):
    """S: list of (species, replicate id, value, block); pairs never share a replicate id; block pairs must match"""
    by={}
    for s,r,v,b in S: by.setdefault(s,[]).append((r,v,b))
    k=sorted(by); rows=[]
    def d(a,b,same): 
        o=[dist(x[1],y[1]) for i,x in enumerate(by[a]) for j,y in enumerate(by[b]) if x[0]!=y[0] and x[2]==y[2] and (not same or i<j)]
        return np.nanmean(o) if len(o) and np.isfinite(o).any() else np.nan
    for i,a in enumerate(k):
        rows.append(('same',a,a,d(a,a,True)))
        for b in k[i+1:]:
            if FAM.get(a)==FAM.get(b): rows.append(('genus' if G(a)==G(b) else 'other',a,b,d(a,b,False)))
    P=pd.DataFrame(rows,columns='level a b d'.split()).dropna(); P['axis']=name; return P
def summ(P,lab):
    gs=sorted({G(x) for x in P.a}|{G(x) for x in P.b}); ix={g:i for i,g in enumerate(gs)}; ga=P.a.map(G).map(ix).values; gb=P.b.map(G).map(ix).values; L=P.level.values; d=P.d.values; M=[L==x for x in('same','genus','other')]
    def st(w):
        ww=np.where(ga==gb,w[ga],w[ga]*w[gb]); return [np.average(d[m],weights=ww[m]) if (ww[m]>0).any() else np.nan for m in M]
    o=st(np.ones(len(gs))); B=np.array([st(rng.multinomial(len(gs),np.ones(len(gs))/len(gs)).astype(float)) for _ in range(NB)]); pos=lambda x:(x[...,1]-x[...,0])/(x[...,2]-x[...,0]); p=pos(np.array(o)); q=np.nanpercentile(pos(B),[2.5,97.5]); dd=B[:,1]-B[:,0]; P1=2*min((1+(dd<=0).sum()),(1+(dd>=0).sum()))/(NB+1)
    return dict(axis=lab,species=len(set(P.a)|set(P.b)),repeated=M[0].sum(),genus_pairs=M[1].sum(),genera=len({G(x) for x in P.a[M[1]]}),same=o[0],genus=o[1],other=o[2],position=p,lo=q[0],hi=q[1],P_genus_vs_same=min(1,P1))
absd=lambda a,b:abs(a-b); ov=lambda a,b:1-np.minimum(a,b).sum(); mh=lambda a,b:1-2*(a*b).sum()/((a*a).sum()+(b*b).sum()); ALL=[];R=[]
def go(name,S,dist,sub=None):
    P=triple(name,S,None,dist); ALL.append(P); R.append(summ(P,name)); 
    for lab,f in (sub or {}).items():
        q=P[P.a.map(FAM).map(f)]; 
        if (q.level=='genus').sum()>=3 and (q.level=='same').sum()>=3: R.append(summ(q,name+' | '+lab))
LN={'Phyllostomidae only':lambda f:f=='Phyllostomidae','other families':lambda f:f!='Phyllostomidae'}
# floor
f=pd.read_csv('../ground_floor_v1/results/rows.csv'); f=f[(f.n>=5)&f.fam.notna()]; f['v']=f.up-f.groupby('forest').up.transform('mean'); f['v']=f.v.fillna(0); go('floor',[(k,r,v,w) for k,r,v,w in zip(f.key,f.forest,f.v,f.world)],absd,LN)
# time and season
import re; src=open('run.py').read(); ns=dict(__file__=os.path.abspath('run.py')); exec(src[:src.index('out=[]')].replace('print(','(lambda *a,**k:None)('),ns); e=ns['e']
for ax,c in(('time of night','slot'),('season','half')):
    S=[]
    for ds,q in e.groupby('dataset'):
        u=q.drop_duplicates(['accepted_key','site','nd','slot']) if c=='slot' else q.drop_duplicates(['accepted_key','site','nd'])
        cats=pd.Index(sorted(u[c].unique()))
        for (s,k),h in u.groupby(['site','accepted_key']):
            if len(h)>=(20 if c=='slot' else 8) and h.nd.nunique()>=5: w=np.bincount(cats.get_indexer(h[c]),minlength=len(cats)).astype(float); S.append((k,s,w/w.sum(),ds))
    go(ax,S,ov)
# plants eaten: one list per species and study
L=pd.read_csv(T+'food_links.csv.gz',low_memory=False); L=L[L.food_kind.str.startswith('plant')&L.accepted_key.notna()&L.food.notna()]; L['pg']=L.food.str.strip().str.split().str[0].str.capitalize(); L=L[L.pg.str.match(r'^[A-Z][a-z]+$',na=False)]; L['rep']=L.study.fillna(L.source).astype(str)+'|'+L.locality.fillna('').astype(str); u=L.drop_duplicates(['accepted_key','rep','food']); cats=pd.Index(sorted(u.pg.unique())); S=[]
for (k,r),h in u.groupby(['accepted_key','rep']):
    if len(h)>=5: w=np.bincount(cats.get_indexer(h.pg),minlength=len(cats)).astype(float); S.append((k,r,w/w.sum(),'x'))
go('plants eaten',S,mh,LN)
# measured traits: one value per species and source, copies of the same number removed
v=pd.read_csv(T+'trait_values.csv.gz',low_memory=False); v=v[(v.estimated!=1)&(v.value>0)&v.accepted_key.notna()]
for t,n in(('mass_g','body mass'),('forearm_mm','forearm'),('aspect_ratio','wing aspect ratio'),('wing_loading_N_m2','wing loading'),('peak_frequency_khz','call pitch'),('call_duration_ms','call length'),('call_bandwidth_khz','call bandwidth'),('digit3_over_digit5','finger ratio')):
    q=v[v.trait==t].copy(); q['v']=np.log(q.value.astype(float)); q['rd']=q.v.round(3); q=q.groupby(['accepted_key','source']).v.median().reset_index(); q['rd']=q.v.round(2); q=q.drop_duplicates(['accepted_key','rd']); m=q.groupby('accepted_key').v.transform('median'); q=q[(q.v-m).abs()<np.log(2)]; go(n,[(k,f'{s}|{i}',x,'x') for i,(k,s,x) in enumerate(zip(q.accepted_key,q.source,q.v))],absd,LN)
R=pd.DataFrame(R); print(R.round(3).to_string(index=False)); R.to_csv('results/axes.csv',index=False); pd.concat(ALL).to_csv('results/axis_pairs.csv.gz',index=False)
