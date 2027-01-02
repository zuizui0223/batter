"""python3 robust.py > results/robust.txt : the main contrast of near_far.py under other choices (exploratory)"""
import os,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); src=open('near_far.py').read(); ns={'__file__':os.path.join(HERE,'near_far.py')}
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index("print('New World:")],ns)
np,pd,G,H,get,fam=[ns[k] for k in 'np pd G H get fam'.split()]; W=ns['ns']['W']; rng=np.random.default_rng(71)
def run(lab,keep=lambda s:True,cut=.01,hh=H,nb=1999,eq=False):
    sp=[s for s in hh.index if len(get(s))>0 and isinstance(fam.get(s),str) and keep(s)]; i,j=np.triu_indices(len(sp),1); h=np.clip(hh[sp].values,0,1); R=[get(s) for s in sp]; c=lambda o:-np.log2(np.maximum(o,cut)); hor=c(np.array([len(R[a]&R[b])/np.sqrt(len(R[a])*len(R[b])) for a,b in zip(i,j)])); u=np.column_stack([h,1-h]); u/=np.sqrt((u*u).sum(1,keepdims=True)); ver=c((u[i]*u[j]).sum(1)); g=np.array([G(s) for s in sp]); f=fam[sp].values
    def st(g):
        m=g[i]==g[j]; w=np.ones(len(i))
        if eq: n=pd.Series(g[i][m]).value_counts(); w[m]=1/n[g[i][m]].values
        s=lambda q:(lambda a,b:b/(a+b))(np.average(hor[q],weights=w[q]),np.average(ver[q],weights=w[q])); return s(~m)-s(m),s(m),s(~m)
    o=st(g); gr=[np.where(f==x)[0] for x in set(f)]; Z=[]
    for _ in range(nb):
        q=g.copy()
        for x in gr: q[x]=g[rng.permutation(x)]
        Z.append(st(q)[0])
    Z=np.array(Z); print('%-34s species %3d: share of up, same genus %.0f%%, other genus %.0f%%; P within family %.4f'%(lab,len(sp),100*o[1],100*o[2],(1+(np.abs(Z-Z.mean())>=abs(o[0]-Z.mean())-1e-12).sum())/(nb+1)))
run('as planned'); run('smallest overlap .05',cut=.05); run('smallest overlap .001',cut=.001); run('each genus equal',eq=True)
E_=W[W.n>=15]; run('15+ captures',hh=E_.groupby('key').apply(lambda q:np.average(q.up,weights=np.minimum(q.n,50)))); run('leaf-nosed bats only',keep=lambda s:fam[s]=='Phyllostomidae')
pg=W[W.n>=5].groupby('key').forest.nunique(); run('2+ forests',hh=H[pg.index[pg>=2]])
for g in pd.Series([G(s) for s in H.index]).value_counts().index[:9]: run('without '+g,keep=lambda s:G(s)!=g,nb=999)
