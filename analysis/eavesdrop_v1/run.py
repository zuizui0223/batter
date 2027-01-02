"""python3 run.py > results/log.txt : see PLAN.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); NB=9999; rng=np.random.default_rng(13); pd.set_option('display.width',200)
f=pd.read_csv('../../database/tables/feeding_passes.csv.gz',low_memory=False); f=f[f.landscape=='Nouragues'].drop_duplicates(['site','layer','file','species']); f['buzz']=f.groupby(['site','layer','file','species']).buzz.transform('max'); s=f.file.str.extract(r'(\d{8})_(\d{6})'); f['t']=(pd.to_datetime(s[0]+s[1],format='%Y%m%d%H%M%S')-pd.Timestamp('2018-04-01')).dt.total_seconds(); print('passes %d, files %d, with a feeding call %d; unreadable times %d'%(len(f),f.file.nunique(),f.buzz.sum(),f.t.isna().sum())); print(f.groupby(['layer','species']).buzz.agg(['size','sum']).unstack(0,fill_value=0).to_string()); f['unit']=f.site+'|'+f.layer+'|'+f.night.astype(str)
def build(lo,hi,single=False):
    R=[]
    for u,h in f.groupby('unit'):
        F=h.groupby('file').agg(t=('t','first'),sp=('species',frozenset)).sort_values('t'); T=F.t.values; a,b=T[0],T[-1]; sp=sorted(h.species.unique()); A={k:np.array([k in x for x in F.sp]) for k in sp}; n=np.array([len(x) for x in F.sp]); h=h.assign(n=h.file.map(dict(zip(F.index,n))))
        for _,r in h.iterrows():
            if r.t-hi<a or r.t+hi>b or (single and r.n>1): continue
            k=(T>=r.t+lo)&(T<=r.t+hi); p=(T<=r.t-lo)&(T>=r.t-hi); oth=(n-A[r.species].astype(int))>0; R.append((u,r.site,r.layer,r.night,r.species,r.t,r.buzz,(k&oth).sum()-(p&oth).sum(),(k&A[r.species]).sum()-(p&A[r.species]).sum(),(k&oth).sum(),(p&oth).sum(),(k&A[r.species]).sum(),(p&A[r.species]).sum()))
    return pd.DataFrame(R,columns='unit site layer night species t buzz other own other_after other_before own_after own_before'.split())
def test(D,c,block=600,nb=NB):
    g=pd.factorize(D.unit+'|'+D.species+'|'+(D.t//block).astype(int).astype(str))[0]; b=D.buzz.values.astype(float); n=np.bincount(g); m=np.bincount(g,b); ok=(m>0)&(m<n); k=ok[g]; D=D[k]; g=pd.factorize(g[k])[0]; b=b[k]; y=D[c].values.astype(float); n=np.bincount(g); m=np.bincount(g,b); w=m*(n-m)/n; yy=y-(np.bincount(g,y)/n)[g]
    st=lambda b:np.bincount(g,b*yy)@(1/m*w)/w.sum()+np.bincount(g,b*yy)@(1/(n-m)*w)/w.sum()
    o=st(b); od=np.argsort(g,kind='stable'); gs=g[od]; Z=[]
    for _ in range(nb): r=rng.random(len(g)); q=np.lexsort((r,gs)); z=np.empty(len(g)); z[od]=b[od][q]; Z.append(st(z))
    Z=np.array(Z); return dict(effect=o,p=(1+(np.abs(Z)>=abs(o)-1e-12).sum())/(nb+1),blocks=len(n),buzz=int(m.sum()),plain=int((n-m).sum()),sd=Z.std(),D=D.assign(g=g))
D=build(15,120); print('\ncues usable %d; files per cue in the 105 s before: other species %.2f, own %.2f'%(len(D),D.other_before.mean(),D.own_before.mean())); M={}
for c,l in(('other','1 MAIN other species come'),('own','2 MAIN own species comes')):
    r=M[c]=test(D,c); d=r['D']; print('%-28s %+.3f files more after a feeding call than after a plain pass (sd by chance %.3f), P %.4f | blocks %d, feeding %d, plain %d | share of the usual number %.0f%%'%(l,r['effect'],r['sd'],r['p'],r['blocks'],r['buzz'],r['plain'],100*r['effect']/d[c+'_before'].mean()))
a,b=sorted((M['other']['p'],M['own']['p'])); print('Holm: other %.4f, own %.4f'%tuple(min(1,2*a) if M[c]['p']==a else min(1,max(2*a,b)) for c in('other','own')))
print('\n## checks'); E=dict(); 
for l,X,bl in(('15-60 s',build(15,60),600),('15-300 s',build(15,300),600),('20 min blocks',D,1200),('files with one species',build(15,120,True),600),('above canopy',D[D.layer=='above'],600),('below canopy',D[D.layer=='below'],600)):
    print('%-24s '%l+'; '.join('%s %+.3f P %.3f (feeding %d)'%(c,*(lambda r:(r['effect'],r['p'],r['buzz']))(test(X,c,bl,1999))) for c in('other','own')))
print('\nafter only, before only (a real response shows after, a swarm already there shows before)')
for c in('other_after','other_before','own_after','own_before'): r=test(D,c,nb=1999); print('%-14s %+.3f P %.3f'%(c,r['effect'],r['p']))
print('\nby night'); 
for c in('other','own'): v=[(k,test(h,c,nb=1)['effect']) for k,h in D.groupby('night') if h.buzz.sum()>3]; print(c,'positive in %d of %d nights'%(sum(x>0 for _,x in v),len(v)),[round(x,2) for _,x in v])
print('\nby the species that feeds'); 
for k,h in D.groupby('species'):
    if h.buzz.sum()>=20: r,q=test(h,'other',nb=1999),test(h,'own',nb=1999); print('%-8s feeding %4d: others %+.3f P %.3f; own %+.3f P %.3f'%(k,r['buzz'],r['effect'],r['p'],q['effect'],q['p']))
D.to_csv('results/cues.csv.gz',index=False)
