"""python3 check.py : headline numbers again with scipy only (no shared code), and body mass by canopy height"""
import json,numpy as np,pandas as pd
from scipy.stats import spearmanr,rankdata
rng=np.random.default_rng(3); S=pd.read_csv('inputs/surveys.csv'); X=pd.read_csv('inputs/traits.csv').set_index('taxon_key'); I=pd.read_csv('inputs/isotope_heights.csv'); I['k']=I.species.replace(dict(artibeus_anderseni='dermanura_anderseni',artibeus_phaeotis='dermanura_phaeotis',artibeus_watsoni='dermanura_watsoni',vampyressa_bidens='vampyriscus_bidens'))
I['r']=I.groupby(['forest','season']).capture_m.rank(pct=True); J=I.groupby(['forest','k']).r.mean().reset_index().rename(columns=dict(forest='landscape_id',k='taxon_key',r='q')); J['method']='capture'; J['panel_id']=J.landscape_id; J['family']='Phyllostomidae'
A=pd.concat([S,J]); A=A[A.landscape_id!='Greensboro'].copy(); A['bone']=A.taxon_key.map(X.bone); A['lev']=A.taxon_key.map(X.bone_level); A['u']=A.landscape_id+'/'+A.method; A['p']=A.u+'/'+A.panel_id.astype(str)
def pool(d,c):
    R={}
    for (u,p),h in d.dropna(subset=[c]).groupby(['u','p']):
        if len(h)>=4 and h.q.nunique()>1 and h[c].nunique()>1: R.setdefault(u,[]).append((np.arctanh(np.clip(spearmanr(h[c],h.q)[0],-.97,.97)),max(len(h)-3,1)))
    z=np.array([sum(a*b for a,b in v)/sum(b for _,b in v) for v in R.values()]); w=np.array([np.mean([b for _,b in v]) for v in R.values()]); return len(z),int((z>0).sum()),round(float(np.tanh((z*w).sum()/w.sum())),3)
print('bone, levels 1-3',pool(A[A.lev<=3],'bone'),'| all levels',pool(A,'bone'),'| without Phyllostomidae, all levels',pool(A[A.family!='Phyllostomidae'],'bone'))
r=pd.DataFrame(json.load(open('inputs/VP8_INPUT.json'))['roemer']).dropna(subset=['p']); print('masts: band',spearmanr(-r.BW,r.p)[0].round(3),'finger',spearmanr(r.D3/r.D5,r.p)[0].round(3),len(r))
print('masts, sorted by band:',[(k,b,p) for k,b,p in r.sort_values('BW')[['species','BW','p']].values.tolist()])
F=pd.read_csv('../guild_structure_v1/results/forests.csv'); can=F.set_index(F.columns[0]).canopy.dropna(); O=[]
for c in('mass','bone'):
    A[c]=A.taxon_key.map(X[c]); z=[]
    for f,h in A[(A.method=='capture')&(A.family=='Phyllostomidae')].dropna(subset=[c]).groupby('landscape_id'):
        g=[(np.arctanh(np.clip(spearmanr(k[c],k.q)[0],-.97,.97)),len(k)-3) for _,k in h.groupby('panel_id') if len(k)>=5 and k.q.nunique()>1]
        if g and f in can.index: z.append((can[f],sum(a*b for a,b in g)/sum(b for _,b in g),np.mean([b for _,b in g])))
    x,y,w=np.array(z).T
    def t(x): xc=x-(w*x).sum()/w.sum(); s=(w*xc**2).sum(); b=(w*xc*y).sum()/s; e=y-(w*y).sum()/w.sum()-b*xc; return b,b/np.sqrt((w*e**2).sum()/(len(x)-2)/s)
    b,t0=t(x); n=np.array([t(rng.permutation(x))[1] for _ in range(4999)]); print(c,'relation to height against canopy height: forests',len(x),'slope per 10 m',round(10*b,3),'P',(1+(abs(n)>=abs(t0)).sum())/5000)
