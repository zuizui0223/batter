"""python3 run.py > results/log.txt : see PLAN.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); T='../../database/tables/'; rng=np.random.default_rng(53); NB=9999; G=lambda k:k.split('_')[0]
Q=pd.read_csv('../apparent_coexistence_v1/results/pairs.csv.gz'); D=pd.read_csv('../apparent_coexistence_v1/results/rows.csv'); CO=set(pd.read_csv(T+'foraging.csv.gz').query("attribute=='status of the group' and value=='genus_consensus_only'").accepted_key); tx=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key'); fam=tx.family
def forests(Q,D,col='hf'):
    out={}; Q=Q.assign(hf=Q.height*Q.food.astype(float),h=Q.height,f=Q.food.astype(float))
    for f,h in D.groupby('forest'):
        k=list(h.key); ix={s:i for i,s in enumerate(k)}; q=Q[(Q.forest==f)&Q.a.isin(ix)&Q.b.isin(ix)]; Z=np.eye(len(k)); i,j=q.a.map(ix).values,q.b.map(ix).values; Z[i,j]=Z[j,i]=q[col].values; out[f]=(k,Z,h.food.values)
    return out
W=lambda Z:(1/Z.sum(-1)).sum(-1)
def share(M,Z): s=M@Z; return np.divide(M,s,out=np.zeros_like(s),where=M>0).sum(1)
def keep(Z,lab,n):
    """mean W of sets with one random member per label"""
    L=pd.factorize(np.array(lab))[0]; m=L.max()+1; r=rng.random((n,len(L))); best=np.full((n,m),-1.); 
    for g in range(m): best[:,g]=r[:,L==g].max(1)
    M=(r==best[:,L]).astype(float); return share(M,Z).mean()
def test(F,lab_of,lab,nb=NB,within_food=True,show=True):
    fs=[f for f in F if len(set(map(lab_of,F[f][0])))<len(F[f][0])]; full=np.array([W(F[f][1]) for f in fs]); o=np.array([keep(F[f][1],[lab_of(k) for k in F[f][0]],500) for f in fs])/full; S=np.array([len(F[f][0]) for f in fs]); N=np.array([len(set(map(lab_of,F[f][0]))) for f in fs]); res=[]
    for wf in ((False,True) if within_food else (False,)):
        Zs=np.zeros((nb,len(fs)))
        for c,f in enumerate(fs):
            k,Z,fo=F[f]; L=pd.factorize(np.array([lab_of(x) for x in k]))[0]; gr=[np.where(fo==x)[0] for x in set(fo)] if wf else [np.arange(len(k))]; P=np.tile(L,(nb,1)); 
            for q in gr: P[:,q]=rng.permuted(P[:,q],axis=1)
            r=rng.random((nb,len(k))); best=np.zeros((nb,L.max()+1)); [np.maximum.at(best,(np.arange(nb),P[:,i]),r[:,i]) for i in range(len(k))]; M=(r==np.take_along_axis(best,P,1)).astype(float); Zs[:,c]=share(M,Z)/full[c]
            # one random member per draw is noisy: average 20 draws
            for _ in range(19):
                r=rng.random((nb,len(k))); best[:]=0; [np.maximum.at(best,(np.arange(nb),P[:,i]),r[:,i]) for i in range(len(k))]; M=(r==np.take_along_axis(best,P,1)).astype(float); Zs[:,c]+=share(M,Z)/full[c]
            Zs[:,c]/=20
        z=Zs.mean(1); res.append((z.mean(),(1+(np.abs(z-z.mean())>=abs(o.mean()-z.mean())-1e-12).sum())/(nb+1),(o>Zs.mean(0)).sum()))
    b=o[rng.integers(0,len(o),(NB,len(o)))].mean(1)
    if show: print('%-34s surveys %2d: species %.1f -> kept %.1f; ways %.2f; kept ways %.0f%% [%.0f, %.0f]; random same number %.0f%% P %.4f (higher in %d)%s'%(lab,len(fs),S.mean(),N.mean(),full.mean(),100*o.mean(),*np.percentile(100*b,[2.5,97.5]),100*res[0][0],res[0][1],res[0][2],'; random within feeding %.0f%% P %.4f (%d)'%(100*res[1][0],res[1][1],res[1][2]) if within_food else ''))
    return fs,S,N,full,o,res
def slopes(F,lab):
    A=np.array([(len(set(map(G,k))),len(k)-len(set(map(G,k))),W(Z)) for k,Z,_ in F.values()],float); X=np.column_stack([np.ones(len(A)),A[:,:2]]); f=lambda i:np.linalg.lstsq(X[i],A[i,2],rcond=None)[0]; o=f(np.arange(len(A))); B=np.array([f(rng.integers(0,len(A),len(A))) for _ in range(4999)]); c=lambda k:np.percentile(B[:,k],[2.5,97.5]); print('%s: one more genus %+.2f ways [%.2f, %.2f]; one more species of a genus already there %+.2f [%.2f, %.2f]; difference P(boot) %.4f; R2 %.2f'%(lab,o[1],*c(1),o[2],*c(2),2*min((B[:,1]<=B[:,2]).mean(),(B[:,1]>B[:,2]).mean()),1-((A[:,2]-X@o)**2).sum()/((A[:,2]-A[:,2].mean())**2).sum())); return A
F=forests(Q,D); print('## MAIN'); fs,S,N,full,o,res=test(F,G,'one species per genus'); p=[r[1] for r in res]; a,b=sorted(p); print('Holm: main 1 %.4f, main 2 %.4f'%tuple(min(1,2*a) if x==a else min(1,max(2*a,b)) for x in p)); pd.DataFrame(dict(forest=fs,species=S,genera=N,ways=full,kept=o)).to_csv('results/forests.csv',index=False)
print('\n## other levels and single axes'); test(F,lambda k:fam.get(k,'?'),'one species per family',1999,False); test(forests(Q,D,'h'),G,'height only',1999); test(forests(Q,D,'f'),G,'feeding only',1999,False)
print('\n## what one more species adds'); A=slopes(F,'nets'); slopes(forests(Q,D,'h'),'nets, height only')
print('\n## checks'); d=D[~D.key.isin(CO)]; test(forests(Q,d),G,'without genus-consensus feeding',1999); [test(forests(Q,D[D.world==w]),G,w+' World',1999) for w in('New','Old')]
for g in D.genus.value_counts().index[:6]: test(forests(Q,D[D.genus!=g]),G,'without '+g,999)
# recordings
R=pd.read_csv('../sound_floors_v1/results/recordings.csv'); R=R[R.groupby('region').key.transform('size')>=4].rename(columns={'region':'forest'}); fg=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key').foraging_group; w=pd.read_csv('../world_rooms_v1/results/species.csv').drop_duplicates('k').set_index('k').food; R['food']=R.key.map(fg).fillna(R.key.map(w)).fillna('aerial'); q=R.merge(R,on='forest'); q=q[q.key_x<q.key_y]; QR=pd.DataFrame(dict(forest=q.forest,a=q.key_x,b=q.key_y,height=1-np.abs(q.y_x-q.y_y),food=q.food_x==q.food_y)); FR=forests(QR,R); print('\n## recordings, %d surveys, %d species'%(R.forest.nunique(),R.key.nunique())); test(FR,G,'one species per genus'); slopes(FR,'recordings')
both={**F,**{'mic '+k:v for k,v in FR.items()}}; test(both,G,'nets and recordings together'); slopes(both,'nets and recordings')
