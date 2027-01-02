"""python3 near_far.py > results/near_far.txt : see PLAN2.md"""
import os,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); src=open('run.py').read(); ns={'__file__':os.path.join(HERE,'run.py')}
a=src.index("W=D[D.world=='New']; print("); b=src.index("print('\\n## MAIN 2 pairs of species');"); c=src.index("def main2(")
with contextlib.redirect_stdout(io.StringIO()): exec(src[:a]+"W=D[D.world=='New']\n"+src[b:c],ns)
np,pd,G,H,get,cm,back,T,t=[ns[k] for k in 'np pd G H get cm back T t'.split()]; rng=np.random.default_rng(67); NB=4999
fam=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; sp=[s for s in H.index if len(get(s))>0 and isinstance(fam.get(s),str)]; i,j=np.triu_indices(len(sp),1); h=np.clip(H[sp].values,0,1); R=[get(s) for s in sp]; cut=lambda o:-np.log2(np.maximum(o,.01)); hor=cut(np.array([len(R[a]&R[b])/np.sqrt(len(R[a])*len(R[b])) for a,b in zip(i,j)])); u=np.column_stack([h,1-h]); u/=np.sqrt((u*u).sum(1,keepdims=True)); ver=cut((u[i]*u[j]).sum(1)); g=np.array([G(s) for s in sp]); f=fam[sp].values; lv=np.where(g[i]==g[j],0,np.where(f[i]==f[j],1,2)); food=t.foraging_group.reindex(sp).values; sf=food[i]==food[j]
print('New World: %d species, %d pairs'%(len(sp),len(i))); sh=lambda q,w=None:(lambda a,b:(a,b,b/(a+b)))(np.average(hor[q],weights=None if w is None else w[q]),np.average(ver[q],weights=None if w is None else w[q]))
for l,q in(('same genus',lv==0),('same family, other genus',lv==1),('other family',lv==2),('same genus, same feeding',(lv==0)&sf),('other genus, same feeding',(lv>0)&sf)): a,b,s=sh(q); print('%-26s pairs %4d: across %.2f halvings, up %.2f halvings, share of up %.0f%%; never meet on the map %.0f%%; median height gap %.0f points'%(l,q.sum(),a,b,100*s,100*(hor[q]>=cut(0)-1e-9).mean(),100*np.median(np.abs(h[i]-h[j])[q])))
st=lambda g:(lambda m:sh(~m)[2]-sh(m)[2])(g[i]==g[j]); o=st(g); Z=np.array([st(g[rng.permutation(len(g))]) for _ in range(NB)]); gr=[np.where(f==x)[0] for x in set(f)]; Y=[]
for _ in range(NB):
    q=g.copy()
    for x in gr: q[x]=g[rng.permutation(x)]
    Y.append(st(q))
Y=np.array(Y); two=lambda Z:(1+(np.abs(Z-Z.mean())>=abs(o-Z.mean())-1e-12).sum())/(NB+1); B=[]; ug=np.unique(g)
for _ in range(1999):
    c=pd.Series(rng.choice(ug,len(ug))).value_counts(); w=np.array([c.get(x,0) for x in g],float); w=w[i]*w[j]; m=g[i]==g[j]; B.append(sh(~m,w)[2]-sh(m,w)[2] if w[m].sum()>0 else np.nan)
print('MAIN share of up, other genus minus same genus: %+.3f [%.3f, %.3f]; P any species %.4f, within family %.4f'%(o,*np.nanpercentile(B,[2.5,97.5]),two(Z),two(Y)))
for n,x in(('across',hor),('up',ver)): d=lambda g:(lambda m:x[~m].mean()-x[m].mean())(g[i]==g[j]); o1=d(g); z=np.array([d(g[rng.permutation(len(g))]) for _ in range(NB)]); print('  %-6s other genus minus same genus %+.2f halvings, P %.4f'%(n,o1,(1+(np.abs(z-z.mean())>=abs(o1-z.mean())-1e-12).sum())/(NB+1)))
# world, map only
k=pd.read_csv('../map3d_check/species.csv.gz').set_index('species'); CE={s:get(s) for s in k.index}; CE={s:v for s,v in CE.items() if v}; S=sorted(CE); new=pd.read_csv('../map3d_check/cells3d.csv.gz').set_index('id').region; reg={s:new.reindex(list(CE[s])).mode().iloc[0] for s in S if new.reindex(list(CE[s])).notna().any()}; S=[s for s in S if s in reg]; ids={c:q for q,c in enumerate(sorted(set().union(*CE.values())))}; A=np.zeros((len(S),len(ids)),np.float32)
for q,s in enumerate(S): A[q,[ids[c] for c in CE[s]]]=1
n=A.sum(1); O=(A@A.T)/np.sqrt(np.outer(n,n)); a,b=np.triu_indices(len(S),1); r=np.array([reg[s] for s in S]); ga=np.array([G(s) for s in S]); fa=k.family.reindex(S).values; m=r[a]==r[b]; x=cut(O[a,b]); print('\nworld: %d species, %d pairs whose ranges centre on the same region'%(len(S),m.sum()))
for l,q in(('same genus',ga[a]==ga[b]),('same family, other genus',(ga[a]!=ga[b])&(fa[a]==fa[b])),('other family',fa[a]!=fa[b])): print('%-26s pairs %6d: across %.2f halvings; never meet %.0f%%'%(l,(q&m).sum(),x[q&m].mean(),100*(O[a,b][q&m]==0).mean()))
