"""python3 genus.py > results/genus.txt : every genus counted once; geography; pairs that share their range; sisters. Follows PLAN2.md, equal weight per genus added after axes.py"""
import os,sys,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); T='../../database/tables/'; rng=np.random.default_rng(41); NB=9999; pd.set_option('display.width',240); pd.set_option('display.max_rows',300)
FAM=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; G=lambda k:k.split('_')[0]
ls=pd.read_csv('../map3d_check/lists.csv.gz'); ss=pd.read_csv('../map3d_check/species.csv.gz').set_index('taxon_id').species; nm=pd.read_csv(T+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key; RG={}
for c,q in zip(ls.id,ls.taxa.astype(str)):
    for i in q.replace(';',' ').replace(',',' ').split(): RG.setdefault(nm.get(ss[int(i)],ss[int(i)]),set()).add(c)
print('range lists: %d places, %d species; columns %s'%(len(ls),len(RG),ls.columns.tolist())); RG={x:v for x,v in RG.items() if isinstance(x,str)}; k=[x for x in sorted(RG) if isinstance(FAM.get(x),str) and len(RG[x])>=1]
def ro(a,b):
    A,B=RG.get(a),RG.get(b); return np.nan if A is None or B is None else len(A&B)/min(len(A),len(B))
ids={p:i for i,p in enumerate(ls.id)}; M=np.zeros((len(k),len(ids)),np.float32)
for i,x in enumerate(k): M[i,[ids[c] for c in RG[x]]]=1
I=M@M.T; n=M.sum(1); O=I/np.minimum.outer(n,n); i,j=np.triu_indices(len(k),1); f=np.array([FAM[x] for x in k]); g=np.array([G(x) for x in k]); m=f[i]==f[j]; i,j=i[m],j[m]; cont=pd.DataFrame(dict(a=np.array(k)[i],b=np.array(k)[j],o=O[i,j],same=g[i]==g[j],fam=f[i]))
print('range overlap (share of the smaller range): same genus %.2f, none at all %.0f%% (%d pairs); other genus, same family %.2f, none %.0f%%'%(cont[cont.same].o.mean(),100*(cont[cont.same].o==0).mean(),cont.same.sum(),cont[~cont.same].o.mean(),100*(cont[~cont.same].o==0).mean()))
s=pd.read_csv(T+'sister_species.csv.gz'); s['o']=[ro(a,b) for a,b in zip(s.a_accepted,s.b_accepted)]; print('sisters: overlap mean %.2f median %.2f, none %.0f%%, over half %.0f%% (n %d)'%(s.o.mean(),s.o.median(),100*(s.o==0).mean(),100*(s.o>.5).mean(),s.o.notna().sum()))
q=s.merge(cont.assign(g=cont.a.map(G)).query('same').groupby('g').o.mean().rename('gm'),left_on=s.a_accepted.map(G),right_index=True); print('within genera with sisters: sister overlap %.2f against genus mean %.2f'%(q.o.mean(),q.gm.mean()))
P=pd.read_csv('results/axis_pairs.csv.gz'); P['ga']=P.a.map(G); P['gb']=P.b.map(G); P['fam']=P.a.map(FAM); P['o']=[1 if a==b else ro(a,b) for a,b in zip(P.a,P.b)]
def table(P,lab,need_same=True):
    R=[]
    for ax,h in P.groupby('axis',sort=False):
        a=h[h.level=='same'].groupby('ga').d.mean(); b=h[h.level=='genus'].groupby('ga').d.mean(); c=h[h.level=='other']; c=pd.concat([c[['ga','d']],c[['gb','d']].rename(columns={'gb':'ga'})]).groupby('ga').d.mean(); t=pd.DataFrame(dict(s=a,g=b,o=c)); t=t.dropna() if need_same else t.dropna(subset=['g','o'])
        if len(t)<4: continue
        x=t.values; B=x[rng.integers(0,len(x),(NB,len(x)))].mean(1); pos=lambda z:(z[...,1]-z[...,0])/(z[...,2]-z[...,0]); sg=lambda d:(1+(np.abs((d*rng.choice([-1,1],(NB,len(d)))).mean(1))>=abs(d.mean())-1e-12).sum())/(NB+1); m=x.mean(0); ci=np.percentile(pos(B),[2.5,97.5]); R.append(dict(axis=ax,genera=len(t),same=m[0],genus=m[1],other=m[2],position=pos(m),lo=ci[0],hi=ci[1],P_genus_vs_same=sg(x[:,1]-x[:,0]),P_other_vs_genus=sg(x[:,2]-x[:,1])))
    R=pd.DataFrame(R); print('\n##',lab); print(R.round(3).to_string(index=False)); return R.assign(set=lab)
keep=[table(P,'all families, each genus once'),table(P[P.fam=='Phyllostomidae'],'leaf-nosed bats'),table(P[P.fam!='Phyllostomidae'],'other families')]
W=P[(P.level=='same')|(P.o>=.25)]; keep+=[table(W,'only pairs that share a quarter of the smaller range'),table(W[W.fam=='Phyllostomidae'],'leaf-nosed bats that share range')]
pd.concat(keep).to_csv('results/genus_axes.csv',index=False)
# do congeners that share their range differ more than congeners that do not?
print('\n## congeners sharing range against congeners apart, paired by genus'); 
for ax,h in P[P.level=='genus'].groupby('axis',sort=False):
    t=pd.DataFrame(dict(w=h[h.o>=.25].groupby('ga').d.mean(),n=h[h.o==0].groupby('ga').d.mean())).dropna()
    if len(t)>=5: d=(t.w-t.n).values; print('%-20s genera %3d together %.3f apart %.3f P %.3f'%(ax,len(t),t.w.mean(),t.n.mean(),(1+(np.abs((d*rng.choice([-1,1],(NB,len(d)))).mean(1))>=abs(d.mean())-1e-12).sum())/(NB+1)))
# sisters
K=P.set_index(['axis','a','b']).d; print('\n## sister pairs, difference against the same genus and the same species'); 
for ax,h in P.groupby('axis',sort=False):
    D={(a,b):d for a,b,d in zip(h.a,h.b,h.d)}; s['d']=[D.get((a,b),D.get((b,a),np.nan)) for a,b in zip(s.a_accepted,s.b_accepted)]; q=s.dropna(subset=['d','o'])
    if len(q)>=8: print('%-20s pairs %3d sisters %.3f | share range (.25+) %.3f n %d, apart %.3f n %d | same species %.3f same genus %.3f other %.3f'%(ax,len(q),q.d.mean(),q[q.o>=.25].d.mean(),(q.o>=.25).sum(),q[q.o<.25].d.mean(),(q.o<.25).sum(),h[h.level=='same'].groupby('ga').d.mean().mean(),h[h.level=='genus'].groupby('ga').d.mean().mean(),h[h.level=='other'].d.mean()))
