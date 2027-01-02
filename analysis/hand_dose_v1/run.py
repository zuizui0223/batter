"""python3 run.py > results/log.txt : see PLAN.md"""
import os,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); W=os.path.join(HERE,'../two_steps_world_v1'); os.chdir(W); src=open('run.py').read(); ns={'__file__':os.path.join(W,'run.py')}; exec(src[:src.index("p1,m1,_=conv(")],ns)
with contextlib.redirect_stdout(io.StringIO()): exec(src[src.index("# step 2 by region"):src.index("print('\\n## step 2, same food")],ns)
os.chdir(HERE); np,pd,t,Y,cm,back,resid,lg=[ns[k] for k in 'np pd t Y cm back resid lg'.split()]; rng=np.random.default_rng(59); NB=9999; G=lambda k:k.split('_')[0]; CUT=[0,.02,.05,.10,9]; LB=['<2%','2-5%','5-10%','10%+']
chol=lambda sp:np.linalg.cholesky(cm.cov_of(np.array([back.get(q,q) for q in sp]))+1e-6*np.eye(len(sp)))
def prep(x,D): D=D[D.key.map(x).notna()]; P=D.merge(D,on=['s','food','set']); P=P[P.key_x<P.key_y]; sp=sorted(set(P.key_x)|set(P.key_y)); ix={s:i for i,s in enumerate(sp)}; return P,sp,P.key_x.map(ix).values,P.key_y.map(ix).values,(P.y_x-P.y_y).values,pd.factorize(P.s)[0],x.reindex(sp).values
def slope(v,i,j,dy,w): d=v[...,i]-v[...,j]; return (w*d*dy).sum(-1)/(w*d*d).sum(-1)
def run(x,D,lab,nb=NB,show=True):
    P,sp,i,j,dy,fo,v=prep(x,D); w=1/np.bincount(fo)[fo]; o=slope(v,i,j,dy,w); sh=np.array([slope(v[rng.permutation(len(v))],i,j,dy,w) for _ in range(nb)]); K=chol(sp); z=rng.standard_normal((nb,len(sp)))@K.T; z=z/z.std(1,keepdims=True)*v.std(); tr=np.concatenate([slope(q,i,j,dy,w) for q in np.array_split(z,20)]); p=[(1+(np.abs(q)>=abs(o)-1e-12).sum())/(nb+1) for q in(sh,tr)]
    if show: print('%-44s surveys %2d species %3d pairs %4d: a 10%% difference goes with %+.1f points of height; P shuffle %.4f, tree %.4f'%(lab,fo.max()+1,len(sp),len(P),100*o*np.log(1.1),*p))
    return o,max(p),(P,sp,i,j,dy,fo,v)
R=lg('digit3_over_digit5'); print('## MAIN hand ratio'); o,p,S=run(R,Y,'hand ratio, all surveys'); P,sp,i,j,dy,fo,v=S
def dose(S,lab,nb=4999,test=True):
    P,sp,i,j,dy,fo,v=S; d=v[i]-v[j]; up=np.where(dy==0,.5,(d>0)==(dy>0)).astype(float); b=np.digitize(np.abs(d),CUT[1:-1]); g=np.sign(d)*dy; r=pd.DataFrame(dict(b=b,up=up,g=g)).groupby('b').agg(pairs=('up','size'),higher=('up','mean'),gap=('g','mean'),bigpair=('g',lambda x:0)); r=r.reindex(range(4)); print('%s: '%lab+' | '.join('%s: %s of %s, mean %+.0f points'%(LB[q],'-' if np.isnan(r.higher[q]) else '%.0f%%'%(100*r.higher[q]),0 if np.isnan(r.pairs[q]) else int(r.pairs[q]),0 if np.isnan(r.gap[q]) else 100*r.gap[q]) for q in range(4)))
    if test:
        def tr(v): d=v[i]-v[j]; u=np.where(dy==0,.5,(d>0)==(dy>0)).astype(float); b=np.digitize(np.abs(d),CUT[1:-1]).astype(float); return np.polyfit(b,u,1)[0] if b.std()>0 else 0
        o=tr(v); a=np.array([tr(v[rng.permutation(len(v))]) for _ in range(nb)]); K=chol(sp); z=rng.standard_normal((nb,len(sp)))@K.T; z=z/z.std(1,keepdims=True)*v.std(); c=np.array([tr(q) for q in z]); print('   rise per step %+.3f, P shuffle %.4f, tree %.4f'%(o,*[(1+(np.abs(q)>=abs(o)-1e-12).sum())/(nb+1) for q in(a,c)]))
    return r
r=dose(S,'dose, all'); r.to_csv('results/dose.csv'); pd.DataFrame(dict(survey=P.s,set=P.set,food=P.food,a=P.key_x,b=P.key_y,hand=v[i]-v[j],height=dy)).to_csv('results/pairs.csv.gz',index=False)
print('\n## parts'); same=(P.key_x.map(G)==P.key_y.map(G)).values
for m,l in((same,'same genus'),(~same,'other genus'),(P.set.str.startswith('New').values,'New World'),(~P.set.str.startswith('New').values,'elsewhere'))+tuple(((P.food==f).values,f) for f in P.food.value_counts().index if (P.food==f).sum()>=30): q=P[m]; print('  ',end=''); dose((q,sp,i[m],j[m],dy[m],pd.factorize(q.s)[0],v),l,test=False)
for l,D in(('New World',Y[Y.set.str.startswith('New')]),('elsewhere',Y[~Y.set.str.startswith('New')]),('fruit',Y[Y.food=='fruit']),('not fruit',Y[Y.food!='fruit'])): run(R,D,l,4999)
print('\n## one pair of species counts once'); k=pd.DataFrame(dict(a=P.key_x,b=P.key_y,d=v[i]-v[j],h=dy)).groupby(['a','b']).mean(); k['up']=(np.sign(k.d)==np.sign(k.h)); k['bin']=pd.cut(k.d.abs(),CUT,labels=LB,right=False); print(k.groupby('bin',observed=False).up.agg(['size','mean']).round(2).T.to_string())
print('\n## leave one genus out'); q=[(g,*run(R,Y[Y.key.map(G)!=g],'',999,False)[:2]) for g in Y.key.map(G).value_counts().index[:15]]; print(', '.join('%s %+.1f (%.3f)'%(g,100*o*np.log(1.1),p) for g,o,p in q))
print('\n## other traits'); TR={'hand':p}
for n,x in(('body mass',lg('mass_g')),('aspect ratio',lg('aspect_ratio')),('wing loading, mass out',resid(lg('wing_loading_N_m2'))),('call pitch',lg('peak_frequency_khz'))): TR[n]=run(x,Y,n)[1]
m=0
for c,k_ in enumerate(sorted(TR,key=TR.get)): m=max(m,min(1,TR[k_]*(len(TR)-c))); print('  Holm %-24s %.4f'%(k_,m))
