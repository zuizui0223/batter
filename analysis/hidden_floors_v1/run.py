"""python3 run.py > results/log.txt : species that share a forest on the map, but not its floors. Descriptive; sampling noise removed by shrinkage."""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); pd.set_option('display.width',230); pd.set_option('display.max_rows',200)
T='../../database/tables/'; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); D=pd.read_csv('../ground_floor_v1/results/rows.csv'); D=D[D.n>=3].copy(); rng=np.random.default_rng(3)
D['food']=D.key.map(t.foraging_group).fillna('unknown'); D.loc[D.fam=='Pteropodidae','food']='fruit'; D.loc[D.food.eq('nectar')&D.fam.eq('Pteropodidae'),'food']='fruit'
D['genus']=D.key.str.split('_').str[0]; k=D.groupby('forest').key.transform('size'); D=D[k>=3].reset_index(drop=True)
# spread of true shares across species inside a forest, after binomial noise
m=D.groupby('forest').up.transform('mean'); noise=(D.up*(1-D.up)/D.n); tot=((D.up-m)**2).sum()/(len(D)-D.forest.nunique()); err=noise.mean(); print('forests %d species %d records %d; variance between species %.3f of which sampling noise %.3f'%(D.forest.nunique(),D.key.nunique(),len(D),tot,err))
mu=D.up.mean(); v=max(tot-err,1e-3); s=mu*(1-mu)/v-1; B=1000; P=np.array([rng.beta(np.maximum(m*s+D.n*D.up,.02),np.maximum((1-m)*s+D.n*(1-D.up),.02)) for _ in range(B)]); print('prior strength %.1f'%s)
D['post']=P.mean(0); D['pU']=(P>2/3).mean(0); D['pL']=(P<1/3).mean(0)
fw=1/D.groupby('forest').key.transform('size'); w=(fw/fw.sum()).values
print('species by floor (weight: forests equal): mostly upper (>2/3) %.0f%%, both %.0f%%, mostly lower (<1/3) %.0f%%'%(100*(w*D.pU).sum(),100*(w*(1-D.pU-D.pL)).sum(),100*(w*D.pL).sum()))
I,J=[],[]
for f,h in D.groupby('forest'): a,b=np.triu_indices(len(h),1); I+=h.index[a].tolist(); J+=h.index[b].tolist()
I,J=np.array(I),np.array(J); d=np.abs(P[:,I]-P[:,J]); Q=pd.DataFrame(dict(forest=D.forest[I].values,a=D.key[I].values,b=D.key[J].values,fa=D.food[I].values,fb=D.food[J].values,ga=D.genus[I].values,gb=D.genus[J].values,d=d.mean(0),far=(d>.5).mean(0),third=(d>1/3).mean(0),meet=(P[:,I]*P[:,J]+(1-P[:,I])*(1-P[:,J])).mean(0),sg=np.sign(D.post[I].values-D.post[J].values),raw=D.up[I].values-D.up[J].values))
pair=lambda a,b:'|'.join(sorted((a,b))); Q['pair']=[pair(a,b) for a,b in zip(Q.a,Q.b)]; Q['world']=Q.forest.map(D.groupby('forest').world.first())
def line(q,lab):
    F=q.groupby('forest')[['far','third','d']].mean(); B=np.array([F.iloc[rng.integers(0,len(F),len(F))].mean().values for _ in range(4000)]); lo,hi=np.percentile(B,[2.5,97.5],axis=0); print('%-34s pairs %5d (%4d different) forests %2d: on mostly different floors (gap over half) %.0f%% [%.0f,%.0f]; gap over a third %.0f%% [%.0f,%.0f]; mean gap %.0f points'%(lab,len(q),q.pair.nunique(),len(F),100*F.far.mean(),100*lo[0],100*hi[0],100*F.third.mean(),100*lo[1],100*hi[1],100*F.d.mean()))
line(Q,'all pairs sharing a forest'); e=(Q.fa==Q.fb)&(Q.fa!='unknown'); line(Q[e],'same food'); line(Q[e&(Q.fa=='fruit')],'both fruit'); line(Q[~e],'different food'); line(Q[Q.ga==Q.gb],'same genus'); line(Q[(Q.world=='New')],'New World'); line(Q[(Q.world=='Old')],'Old World')
# pairs met again and again
Q['first']=np.where(Q.a<Q.b,1,-1); Q['x']=Q.raw*Q['first']; G=Q.groupby('pair').agg(forests=('forest','nunique'),gap=('x','mean'),top=('x',lambda v:(v>0).sum()),low=('x',lambda v:(v<0).sum()),fa=('fa','first'),fb=('fb','first'),same=('fa','size')); G=G[G.forests>=6]; G['cons']=G[['top','low']].max(axis=1)/G.forests; G['samefood']=[a==b for a,b in zip(G.fa,G.fb)]
print('\nrepeated pairs (6+ forests):',len(G),'same food',G.samefood.sum()); print('same food, largest steady gaps'); print(G[G.samefood].assign(ag=G.gap.abs()).sort_values('ag',ascending=False).head(16)[['forests','gap','cons','fa']].round(2).to_string())
print('same genus'); print(G[[p.split('|')[0].split('_')[0]==p.split('|')[1].split('_')[0] for p in G.index]].assign(ag=lambda z:z.gap.abs()).sort_values('ag',ascending=False).head(14)[['forests','gap','cons','fa']].round(2).to_string())
S=D.groupby('key').agg(up=('up','mean'),sd=('up','std'),forests=('forest','nunique'),food=('food','first'),n=('n','sum'),fam=('fam','first')); S['finger']=t.digit3_over_digit5.reindex(S.index); S.to_csv('results/species.csv'); Q.to_csv('results/pairs.csv.gz',index=False); D.to_csv('results/rows.csv',index=False)
print('\nspecies in 6+ forests'); print(S[S.forests>=6].sort_values('up').round(2).to_string())
