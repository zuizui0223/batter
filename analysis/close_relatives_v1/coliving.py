"""python3 coliving.py > results/coliving.txt : pairs of the same genus that live in the same forest (35 forests) - on which axis does each pair part?"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); T='../../database/tables/'; rng=np.random.default_rng(51); NB=9999; pd.set_option('display.width',240); pd.set_option('display.max_rows',300); pd.set_option('display.max_colwidth',60); G=lambda k:k.split('_')[0]
f=pd.read_csv('../ground_floor_v1/results/rows.csv'); f=f[(f.n>=5)&f.fam.notna()]; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); s=pd.read_csv(T+'sister_species.csv.gz'); SIS={frozenset(x) for x in zip(s.a_accepted,s.b_accepted)}
L=pd.read_csv(T+'food_links.csv.gz',low_memory=False); L=L[L.food_kind.str.startswith('plant')&L.accepted_key.notna()&L.food.notna()]; L['pg']=L.food.str.strip().str.split().str[0].str.capitalize(); L=L[L.pg.str.match(r'^[A-Z][a-z]+$',na=False)]; L['rep']=L.study.fillna(L.source).astype(str)+'|'+L.locality.fillna('').astype(str); u=L.drop_duplicates(['accepted_key','rep','food']); w=pd.crosstab(u.accepted_key,u.pg); w=w[w.sum(1)>=15]; MH=lambda a,b:1-2*(a*b).sum()/((a*(a-1)).sum()/(a.sum()*(a.sum()-1))*a.sum()*b.sum()+(b*(b-1)).sum()/(b.sum()*(b.sum()-1))*a.sum()*b.sum())
R=[]
for fo,h in f.groupby('forest'):
    h=h.sort_values('key'); k=h.key.values; up=h.up.values; fa=h.fam.values
    for i in range(len(k)):
        for j in range(i+1,len(k)):
            if fa[i]!=fa[j]: continue
            a,b=k[i],k[j]; R.append(dict(forest=fo,a=a,b=b,fam=fa[i],same=G(a)==G(b),floor=up[j]-up[i],nmin=min(h.n.values[i],h.n.values[j])))
R=pd.DataFrame(R); N=R.groupby(['a','b','fam','same']).agg(forests=('forest','nunique'),floor=('floor','mean'),absfloor=('floor',lambda x:x.abs().mean())).reset_index(); N['floor']=N.floor.abs()
for c,n in(('mass_g','mass'),('peak_frequency_khz','pitch'),('call_duration_ms','length'),('digit3_over_digit5','finger'),('aspect_ratio','wing'),('wing_loading_N_m2','loading')): x=np.log(t[c]); N[n]=(N.a.map(x)-N.b.map(x)).abs()
N['food']=[MH(w.loc[a].values.astype(float),w.loc[b].values.astype(float)) if a in w.index and b in w.index else np.nan for a,b in zip(N.a,N.b)]; N['sister']=[frozenset((a,b)) in SIS for a,b in zip(N.a,N.b)]
print('pairs of one family sharing a forest: same genus %d (%d sisters), other genus %d'%(N.same.sum(),N[N.same].sister.sum(),(~N.same).sum())); ga=N.a.map(G).values; gb=N.b.map(G).values; gs=np.array(sorted(set(ga)|set(gb))); ix={g:i for i,g in enumerate(gs)}; ga=np.array([ix[x] for x in ga]); gb=np.array([ix[x] for x in gb])
for lab,sel in(('all',np.ones(len(N),bool)),('leaf-nosed',(N.fam=='Phyllostomidae').values)):
    print('\n##',lab); 
    for ax in('floor','food','mass','pitch','length','finger','wing','loading'):
        ok=sel&N[ax].notna().values; d=N[ax].values; m=N.same.values; A,B=ok&m,ok&~m
        if A.sum()<8: continue
        cut=np.median(d[B]); B_=[]; 
        for _ in range(1999):
            c=rng.multinomial(len(gs),np.ones(len(gs))/len(gs)); wt=np.where(ga==gb,c[ga],c[ga]*c[gb]); 
            if wt[A].sum() and wt[B].sum(): B_.append((np.average(d[A],weights=wt[A])/np.average(d[B],weights=wt[B]),np.average(d[A]>cut,weights=wt[A])))
        B_=np.percentile(np.array(B_),[2.5,97.5],axis=0); print('%-7s same genus %3d pairs %2d genera: mean %.3f, other genus (%d pairs) %.3f; ratio %.2f [%.2f,%.2f]; share of congeners past the median other-genus gap %.0f%% [%.0f,%.0f]'%(ax,A.sum(),len(set(ga[A])),d[A].mean(),B.sum(),d[B].mean(),d[A].mean()/d[B].mean(),B_[0,0],B_[1,0],100*(d[A]>cut).mean(),100*B_[0,1],100*B_[1,1]))
N.to_csv('results/coliving_pairs.csv',index=False); q=N[N.same&(N.forests>=2)].sort_values('forests',ascending=False); print(q[['a','b','forests','floor','food','mass','pitch','finger','wing','sister']].round(2).head(45).to_string(index=False))
print('\n## plants of the best-known congeners (share of records by plant genus)'); 
for g in('artibeus','carollia','sturnira','dermanura','platyrrhinus','glossophaga','phyllostomus','uroderma','vampyressa'):
    for k in w.index[w.index.str.startswith(g+'_')]: x=w.loc[k]/w.loc[k].sum(); print('%-28s %4d  %s'%(k,w.loc[k].sum(),', '.join('%s %.0f'%(a,100*b) for a,b in x.nlargest(5).items())))
