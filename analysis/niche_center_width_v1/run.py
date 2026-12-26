"""python3 run.py : see PLAN.md"""
import os,sys,json; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../species_share_v1')); import numpy as np,pandas as pd; from scipy.stats import t as T_; import importlib.util as U; sp=U.spec_from_file_location('share',os.path.join(HERE,'../species_share_v1/run.py')); M=U.module_from_spec(sp); sp.loader.exec_module(M); os.chdir(HERE)
P=pd.read_csv('../conditional_niche_width_v1/profiles.csv'); P=P[P.method=='capture']
def prof(c,e): p=c/e; p=p/p.sum(-1,keepdims=True); z=np.linspace(0,1,c.shape[-1]); m=p@z; return m,np.sqrt(np.maximum(p@z**2-m**2,0))
def table(minn=10,three=False):
    r=[]; g=np.random.default_rng(4)
    for (f,k),h in P.groupby(['forest','key']):
        c=np.sum([json.loads(x) for x in h.counts],0).astype(float); e=np.array(json.loads(h.efforts.iloc[0]),float); e=e/e.mean()
        if three and len(c)>3: i=np.array({4:[0,1,1,2],5:[0,1,1,1,2]}[len(c)]); c,e=np.bincount(i,c),np.bincount(i,e)/np.bincount(i)
        if c.sum()<minn: continue
        m,w=prof(c,e); q=(c+.5)/(c+.5).sum(); B=g.multinomial(int(round(c.sum())),q,500).astype(float); mb,wb=prof(B+1e-9,e); r.append((f,k,c.sum(),m,w,mb.var(),mb,wb))
    d=pd.DataFrame(r,columns=['landscape_id','key','n','center','width','vc','mb','wb']); X=lambda m:np.column_stack([np.ones(len(m)),m,m*m]); b=np.linalg.lstsq(X(d.center.values),d.width.values,rcond=None)[0]
    d['shape']=d.width-X(d.center.values)@b; d['vs']=[(wb-X(mb)@b).var() for mb,wb in zip(d.mb,d.wb)]; d['vw']=[wb.var() for wb in d.wb]; return d.drop(columns=['mb','wb'])
V={'center':'vc','width':'vw','shape':'vs'}
def share(d,x):
    s=d[x].std(); h=d.assign(y=d[x]/s,v=np.maximum(d[V[x]]/s**2,1e-4)); (a,b,c),_=M.comp(h); return b/(b+c),b,c
def main(nm,d,perm=999):
    fs=sorted(d.landscape_id.unique()); g=np.random.default_rng(5); d=d.sort_values('landscape_id').reset_index(drop=True); o={x:share(d,x) for x in V}; J={x:np.array([share(d[d.landscape_id!=f],x)[0] for f in fs]) for x in V}; pv={}
    for x in('center','shape','width'):
        z=[]
        for _ in range(perm): e=d.copy(); e['key']=d.groupby('landscape_id').key.transform(lambda k:g.permutation(k.values)); z.append(share(e,x)[1])
        pv[x]=(1+np.sum(np.array(z)>=o[x][1]-1e-12))/(perm+1)
    n=len(fs); dj=J['center']-J['shape']; se=np.sqrt((n-1)/n*((dj-dj.mean())**2).sum()); q=T_.ppf(.975,n-1); D=o['center'][0]-o['shape'][0]
    print(f"\n{nm}: forests {n}, rows {len(d)}, species {d.key.nunique()}, in two or more forests {(d.groupby('key').size()>1).sum()}")
    for x in V: print(f"  {x:7s} species share {o[x][0]:.2f} (species {o[x][1]:.2f}, species x forest {o[x][2]:.2f}, error {(d[V[x]]/d[x].var()).mean():.2f}) leaving one forest out {J[x].min():.2f}-{J[x].max():.2f}  P {pv.get(x,np.nan):.3f}")
    print(f"  contrast center - shape {D:.2f} [{D-q*se:.2f}, {D+q*se:.2f}]",flush=True)
    # plain check: same species in two forests, deviations from the forest mean
    for x in V:
        r=d[x]-d.groupby('landscape_id')[x].transform('mean'); a,b=[],[]
        for _,i in d.groupby('key').groups.items():
            for u in i:
                for w in i:
                    if u<w: a+=[r[u],r[w]]; b+=[r[w],r[u]]
        print(f"  {x}: correlation between forests, same species {np.corrcoef(a,b)[0,1]:.2f} ({len(a)//2} pairs)")
d=table(); d.to_csv('results/profiles.csv',index=False); print(d.groupby('landscape_id').size().to_dict()); main('MAIN 10 or more records',d); main('20 or more records',table(20),199); main('three layers',table(10,True),199)
print('\nB variance between species removed by one trait'); S=M.S; Z=lambda x:(x-x.mean())/x.std()
def cut(h,x): b0=M.comp(h)[0][1]; b1=M.comp(h,np.column_stack([np.ones(len(h)),Z(h[x])]))[0][1]; return 1-b1/b0
c=S[(S.method=='capture')&(S.n>=5)&(S.family=='Phyllostomidae')].dropna(subset=['bone','mass']); a=S[(S.method=='acoustic')&(S.n>=5)&(S.inv.fillna(100)>=90)&~S.hd.astype(bool)].dropna(subset=['peak','mass'])
for nm,h,xs in(('Phyllostomidae captures',c,('bone','mass')),('insect-eaters recorded',a,('peak','mass'))):
    for x in xs:
        o=cut(h,x); iv=[]
        for u in('landscape_id','key'): j=np.array([cut(h[h[u]!=k],x) for k in h[u].unique()]); n=len(j); se=np.sqrt((n-1)/n*((j-j.mean())**2).sum()); q=T_.ppf(.975,n-1); iv.append((o-q*se,o+q*se))
        lo,hi=max(iv,key=lambda i:i[1]-i[0]); g=np.random.default_rng(6); u=h.drop_duplicates('key').set_index('key')[x]; z=[cut(h.assign(**{x:h.key.map(pd.Series(g.permutation(u.values),index=u.index))}),x) for _ in range(499)]; print(f"  {nm} {x}: {o:.0%} [{lo:.0%}, {hi:.0%}] P {(1+np.sum(np.array(z)>=o))/500:.3f} (species {h.key.nunique()}, forests {h.landscape_id.nunique()})",flush=True)
