"""python3 rooms.py > results/rooms.txt : see PLAN2.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); rng=np.random.default_rng(22); NB=9999
D=pd.read_csv('results/rows.csv'); ok=D.groupby('forest').food.nunique(); D=D[D.forest.isin(ok.index[ok>=3])].reset_index(drop=True); W=D[D.world=='New'].reset_index(drop=True); print('forests with 3+ kinds of food: %d, New World %d (%d species)'%(D.forest.nunique(),W.forest.nunique(),W.key.nunique()))
def left(up,food):
    food=pd.factorize(np.asarray(food,dtype=object))[0]; up=np.asarray(up,float)
    k=len(up); h=1-np.abs(up[:,None]-up[None]); e=(food[:,None]==food[None]); m=~np.eye(k,dtype=bool); return (h*m).sum()/k,(e*m).sum()/k,(h*e*m).sum()/k
def slope(x,y): x,y=np.log(x),np.log(y); return np.cov(x,y)[0,1]/x.var(ddof=1)
def table(D,col='post'):
    return pd.DataFrame([(f,len(h),*left(h[col].values,h.food.values)) for f,h in D.groupby('forest')],columns='forest k height food both'.split())
S=W.groupby('key').agg(post=('post','mean'),food=('food','first'),n=('forest','nunique'))
def run(D,S,lab):
    A=table(D); x=A.k.values-1.; o=[slope(x,A[c].values) for c in('height','food','both')]; B=[]
    for _ in range(4000):
        i=rng.integers(0,len(A),len(A))
        if len(np.unique(x[i]))>2: B.append([slope(x[i],A[c].values[i]) for c in('height','food','both')])
    ci=np.percentile(B,[2.5,97.5],axis=0); p=(S.n/S.n.sum()).values; up,fo=S.post.values,S.food.values; Z=[]; lv=[]
    for _ in range(NB if lab=='MAIN' else 1999):
        y=[]
        for k in A.k: i=rng.choice(len(S),k,replace=False,p=p); y.append(left(up[i],fo[i]))
        y=np.maximum(np.array(y),.05); Z.append([slope(x,y[:,c]) for c in range(3)]); lv.append(y[:,2])
    Z=np.array(Z); lv=np.array(lv).mean(0); print('\n## %s: forests %d, species per forest %d to %d'%(lab,len(A),A.k.min(),A.k.max()))
    for c,n in enumerate(('height','food type','height x food type')): print('%-22s slope %.2f [%.2f, %.2f]; drawn at random %.2f [%.2f, %.2f]; P %.4f'%(n,o[c],ci[0,c],ci[1,c],Z[:,c].mean(),*np.percentile(Z[:,c],[2.5,97.5]),(1+(np.abs(Z[:,c]-Z[:,c].mean())>=abs(o[c]-Z[:,c].mean())).sum())/(len(Z)+1)))
    return A.assign(random=lv)
A=run(W,S,'MAIN'); print(A.sort_values('k').round(1).to_string(index=False)); A.to_csv('results/rooms.csv',index=False); run(D,D.groupby('key').agg(post=('post','mean'),food=('food','first'),n=('forest','nunique')),'both worlds'); run(W[W.groupby('forest').key.transform('size')>=14],S,'forests with 14+ species')
# same number of captures in every forest
print('\n## equal captures'); N=W.groupby('forest').n.sum(); print(N.sort_values().astype(int).to_dict())
for m in(150,300):
    U=W[W.forest.isin(N.index[N>=m])]; r=[]; q=[]
    for _ in range(400):
        R=[]
        for f,h in U.groupby('forest'):
            c=rng.multivariate_hypergeometric(h.n.round().astype(int).values,m); g=h[c>=1]; 
            if len(g)>=4: R.append((len(g),*left(g.post.values,g.food.values)))
        R=np.array(R); r.append(slope(R[:,0]-1,np.maximum(R[:,3],.05))); q.append(R[:,0].mean())
    print('%d captures each: forests %d, mean species %.0f, slope height x food %.2f [%.2f, %.2f]'%(m,U.forest.nunique(),np.mean(q),np.mean(r),*np.percentile(r,[2.5,97.5])))
# rooms: 3 floors x food type
W['floor']=np.select([W.post>2/3,W.post<1/3],['upper','lower'],'both'); X=W.groupby('forest').apply(lambda h:pd.Series(dict(species=len(h),rooms=h.groupby(['floor','food']).ngroups,per_room=len(h)/h.groupby(['floor','food']).ngroups)),include_groups=False); print('\nrooms in use: slope of log rooms on log species %.2f, species per room %.2f'%(slope(X.species.values,X.rooms.values),slope(X.species.values,X.per_room.values))); print(X.sort_values('species').round(1).to_string())
