"""python3 run.py > results/log.txt : see PLAN.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); T='../../database/tables/'; rng=np.random.default_rng(12); NB=9999; pd.set_option('display.width',230); pd.set_option('display.max_rows',200); G=lambda k:k.split('_')[0]
D=pd.read_csv('../hidden_floors_v1/results/rows.csv'); D=D[D.groupby('forest').key.transform('size')>=5].reset_index(drop=True); t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); print('unknown food:',D[D.food=='unknown'].key.unique().tolist()); v=t[['diet_fruit_pct','diet_nectar_pct']].fillna(0); D['food']=[('fruit' if v.diet_fruit_pct.get(k,0)>=50 else 'nectar' if v.diet_nectar_pct.get(k,0)>=50 else 'aerial') if f=='unknown' else f for k,f in zip(D.key,D.food)]
src=open('../hidden_floors_v1/run.py').read(); m=D.groupby('forest').up.transform('mean'); noise=(D.up*(1-D.up)/D.n); tot=((D.up-m)**2).sum()/(len(D)-D.forest.nunique()); mu=D.up.mean(); s=mu*(1-mu)/max(tot-noise.mean(),1e-3)-1; P=np.array([rng.beta(np.maximum(m*s+D.n*D.up,.02),np.maximum((1-m)*s+D.n*(1-D.up),.02)) for _ in range(1000)])
L=pd.read_csv(T+'food_links.csv.gz',low_memory=False); L=L[L.food_kind.str.startswith('plant')&L.accepted_key.notna()&L.food.notna()]; L['pg']=L.food.str.strip().str.replace('_',' ').str.split().str[0].str.capitalize(); L=L[L.pg.str.match(r'^[A-Z][a-z]+$',na=False)]; L['rep']=L.study.fillna(L.source).astype(str)+'|'+L.locality.fillna('').astype(str); w=pd.crosstab(*[L.drop_duplicates(['accepted_key','rep','food'])[c] for c in('accepted_key','pg')]); w=w[w.sum(axis=1)>=15].astype(float)
def mor(a,b): A,B=a.sum(),b.sum(); return min(1,2*(a*b).sum()/(((a*(a-1)).sum()/(A*(A-1))+(b*(b-1)).sum()/(B*(B-1)))*A*B))
Q=[]
for f,h in D.groupby('forest'):
    ix=h.index.values
    for x in range(len(ix)):
        for y in range(x+1,len(ix)):
            i,j=ix[x],ix[y]; a,b=D.key[i],D.key[j]; pl=D.food[i] in('fruit','nectar') and D.food[j] in('fruit','nectar'); M=mor(w.loc[a].values,w.loc[b].values) if pl and a in w.index and b in w.index else np.nan; Q.append((f,i,j,a,b,1-np.abs(P[:,i]-P[:,j]).mean(),D.food[i]==D.food[j],M,G(a)==G(b)))
Q=pd.DataFrame(Q,columns='forest i j a b height food plants genus'.split()); Q['hf']=Q.height*Q.food; Q['fine']=np.where(Q.plants.notna(),Q.plants,Q.food.astype(float)); Q['all']=Q.height*Q.fine
K=D.groupby('forest').size(); c=2/K
F=pd.DataFrame({n:Q.groupby('forest')[x].sum()*c for n,x in(('height','height'),('food type','food'),('height x food type','hf'),('food, plants','fine'),('height x food, plants','all'))}); F.insert(0,'flat',K-1.0); F['kept genus flat']=Q.groupby('forest').genus.sum()*c; F['kept genus hf']=(Q.hf*Q.genus).groupby(Q.forest).sum()*c
print('\nforests %d, species %d, pairs %d (%d different)'%(len(K),D.key.nunique(),len(Q),Q.drop_duplicates(['a','b']).shape[0])); ix=rng.integers(0,len(F),(NB,len(F))); R=F.div(F.flat,axis=0)
for n in F.columns[:6]: b=F[n].values[ix].mean(1)/F.flat.values[ix].mean(1); print('%-24s neighbours per species %5.1f = %3.0f%% of flat [%.0f, %.0f]'%(n,F[n].mean(),100*F[n].mean()/F.flat.mean(),*np.percentile(100*b,[2.5,97.5])))
print('same genus: %.0f%% of flat neighbours, %.0f%% of those left after height x food type'%(100*F['kept genus flat'].mean()/F.flat.mean(),100*F['kept genus hf'].mean()/F['height x food type'].mean())); q=Q; u=lambda m:100*(q[m].hf).mean(); print('how much of a pair is left: same genus %.0f%%, other genus %.0f%%; same food type, other genus %.0f%%'%(u(q.genus),u(~q.genus),u(~q.genus&q.food)))
# tests
def groups(by): return [v for _,v in D.groupby(by).groups.items() if len(v)>1]
g=D.key.map(G).values; codes=pd.factorize(g)[0]; i,j=Q.i.values,Q.j.values; fw=(c.loc[Q.forest].values)
st=lambda z:(Q.hf.values*fw*(z[i]==z[j])).sum()/(Q.hf.values*fw).sum(); o=st(codes); gr=[np.array(x) for x in groups(['forest','food'])]; Z=[]
for _ in range(NB):
    z=codes.copy()
    for x in gr: z[x]=codes[rng.permutation(x)]
    Z.append(st(z))
Z=np.array(Z); p1=(1+(np.abs(Z-Z.mean())>=abs(o-Z.mean())-1e-12).sum())/(NB+1); print('\n1 same genus among what is left: %.1f%%, by chance %.1f%%, P %.4f'%(100*o,100*Z.mean(),p1))
pm=P[:200]; gr=[np.array(x) for x in groups(['forest'])]; sm=Q.food.values
def st2(ix_): h=1-np.abs(pm[:,ix_[i]]-pm[:,ix_[j]]).mean(0); return np.average(h[sm],weights=fw[sm])
o2=st2(np.arange(len(D))); Z=[]
for _ in range(1999):
    z=np.arange(len(D))
    for x in gr: z[x]=rng.permutation(x)
    Z.append(st2(z))
Z=np.array(Z); p2=(1+(np.abs(Z-Z.mean())>=abs(o2-Z.mean())-1e-12).sum())/2000; print('2 height overlap of same-food pairs: %.3f, by chance %.3f, P %.4f'%(o2,Z.mean(),p2)); a,b=sorted((p1,p2)); print('Holm: %s'%{('1' if p1==a else '2'):round(min(1,2*a),4),('2' if p1==a else '1'):round(min(1,max(2*a,b)),4)})
print('\nby forest'); print(F.assign(species=K).sort_values('species',ascending=False).round(1).to_string()); F.to_csv('results/forests.csv'); Q.drop(columns=['i','j']).to_csv('results/pairs.csv.gz',index=False); D.to_csv('results/rows.csv',index=False)
# rooms of one forest: main floor x food type
D['floor']=np.where(P.mean(0)>2/3,'upper',np.where(P.mean(0)<1/3,'lower','both'))
for f in K.nlargest(3).index: h=D[D.forest==f]; print('\n'+f,len(h)); print(h.groupby(['floor','food']).key.agg(lambda x:'%d: '%len(x)+', '.join(x)).to_string())
# finer nets
R_=pd.read_csv(T+'layer_records.csv.gz',low_memory=False); S={'A2:salto_three_layers':None,'A2:southern_three_layers:PedrasGrandes':None,'A2:southern_three_layers:Paranapiacaba':None,'B:pakitza':None,'B:san_rafael_4':None,'A2:bdffp_2020_f':None}; print('\n## nets with 3 or more levels')
for k in S:
    q=R_[(R_.source_id==k)&R_.accepted_key.notna()&R_['count'].notna()]; X=q.groupby(['accepted_key','layer'])['count'].sum().unstack(fill_value=0); X=X[X.sum(axis=1)>=5]; 
    if len(X)<5: print(k,'too few'); continue
    o=q.groupby('layer').layer_rank.first().sort_values().index.tolist(); X=X[[x for x in o if x in X]].values.astype(float); N=X.sum(1); ov=lambda p:np.mean([np.minimum(p[a],p[b]).sum() for a in range(len(p)) for b in range(a+1,len(p))]); p=X/N[:,None]; pool=X.sum(0)/X.sum(); e=np.mean([ov(np.array([rng.multinomial(int(n),pool)/n for n in N])) for _ in range(300)]); half=X.shape[1]//2; two=np.column_stack([X[:,:half].sum(1),X[:,half:].sum(1)]); p2_=two/N[:,None]; pl=two.sum(0)/two.sum(); e2=np.mean([ov(np.array([rng.multinomial(int(n),pl)/n for n in N])) for _ in range(300)]); print('%-42s species %2d levels %d: overlap %.2f (if all alike %.2f) -> %.0f%%; same nets in two levels %.2f (%.2f) -> %.0f%%'%(k,len(X),X.shape[1],ov(p),e,100*ov(p)/e,ov(p2_),e2,100*ov(p2_)/e2))
