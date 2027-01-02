"""python3 run.py > results/log.txt : do fruit bats without laryngeal echolocation stay off the ground floor of forests? See PLAN.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); pd.set_option('display.width',240)
T='../../database/tables/'; S=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); NB=9999; rng=np.random.default_rng(11)
# New World: effort-corrected shares already in the database
f=pd.read_csv(T+'forest_species.csv.gz',low_memory=False); f=f[(f.method=='capture')&f.value_kind.str.startswith('share')&f.accepted_key.notna()]; f['known']=f.origin!='database, effort unknown'
f=f.groupby(['landscape_id','accepted_key']).apply(lambda q:pd.Series(dict(n=q.records.sum(),up=np.average(q.upper_share,weights=q.records.clip(lower=1)),known=q.known.all())),include_groups=False).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'}); f['fam']=f.key.map(S); nw=f.groupby('forest').fam.transform(lambda x:(x=='Phyllostomidae').any()); N=f[nw].assign(world='New')
# Old World: counts and efforts
L=pd.read_csv(T+'layer_records.csv.gz',low_memory=False); use={'A:Henry2004_Tai':'Tai','A:capture_Makiling':'Makiling','A:capture_Palanan':'Palanan','A:Alviola1999_Sibulan':'Sibulan','B:francis_Kuala_Lompat':'Kuala Lompat','B:francis_Sepilok':'Sepilok','B:tanshi2021_effort':'Afi','Bb:mulanje_fruit':'Mulanje','Bb:simandou_bounds':'Simandou'}
q=L[L.source_id.isin(use)&L.accepted_key.notna()&L['count'].notna()].copy(); q['forest']=q.source_id.map(use); q['side']=q.layer.map({'lower':'lo','ground':'lo','upper':'up','subcanopy':'up','canopy':'up'}); q=q.dropna(subset=['side'])
g=q.groupby(['forest','station','period','side','accepted_key'],dropna=False).agg(c=('count','sum'),e=('effort','first')).reset_index(); g=g.groupby(['forest','accepted_key','side']).agg(c=('c','sum'),e=('e','sum')).unstack(fill_value=0); O=pd.DataFrame(dict(n=g.c.sum(axis=1),up=(g.c.up/g.e.up)/((g.c.up/g.e.up)+(g.c.lo/g.e.lo)))).reset_index().rename(columns={'accepted_key':'key'}); O['fam']=O.key.map(S); O['known']=True; O['world']='Old'
D=pd.concat([N,O],ignore_index=True).dropna(subset=['up']); D['plant']=np.where(D.world=='New',(D.fam=='Phyllostomidae')&D.key.map(t.foraging_group).isin(['fruit','nectar']),D.fam=='Pteropodidae'); D['echo']=~D.plant
D.to_csv('results/rows.csv',index=False)
def H1(D,cut=.5,minn=3,lab=''):
    p=D[D.plant&(D.n>=minn)]; a=p.groupby(['world','forest']).up.agg(low=lambda v:(v<cut).mean(),mean='mean',sd='std',k='size').reset_index(); a=a[a.k>=3]; w=(a.world=='Old').values; o=[]
    for m in('low','mean','sd'):
        v=a[m].values; d=v[w].mean()-v[~w].mean(); z=np.array([(lambda s:v[s].mean()-v[~s].mean())(rng.permutation(w)) for _ in range(NB)]); b=[rng.choice(v[w],w.sum()).mean()-rng.choice(v[~w],(~w).sum()).mean() for _ in range(NB)]; o.append((m,v[w].mean(),v[~w].mean(),d,*np.percentile(b,[2.5,97.5]),(1+(np.abs(z)>=abs(d)-1e-12).sum())/(NB+1)))
    print(f'\n## H1 {lab} cut {cut}, {minn}+ captures: Old {w.sum()} forests {p[p.world=="Old"].key.nunique()} species; New {(~w).sum()} forests {p[p.world=="New"].key.nunique()} species'); print(pd.DataFrame(o,columns='measure Old New difference lo hi P'.split()).round(4).to_string(index=False)); return o[0][-1],a
p1,a=H1(D,lab='MAIN'); print(a.round(2).to_string())
for c in(.25,.33): H1(D,cut=c,lab='cut')
H1(D[D.known],lab='effort known'); H1(D,minn=5,lab='5+ captures')
# H2 species means
M=D[D.plant&(D.n>=3)].groupby(['world','key']).agg(up=('up','mean'),forests=('forest','nunique')).reset_index(); add=pd.read_csv('../macro_vertical_food_v1/results/bats_only_species_added.csv').set_index('consumer'); M['finger']=np.log(M.key.map(t.digit3_over_digit5)).fillna(M.key.map(add.finger)); M['mass']=np.log(M.key.map(t.mass_g)); M['food']=M.key.map(add.value); M['old']=(M.world=='Old').astype(float); M['genus']=M.key.str.split('_').str[0]
print('\n## species'); print(M.groupby('world')[['up','finger','mass','food']].agg(['mean','std','count']).round(2).to_string()); print('species with mean upper share under .5:',M.groupby('world').up.agg(lambda v:f'{(v<.5).sum()}/{len(v)}').to_dict()); print(M[(M.world=='Old')].sort_values('up').round(2).to_string())
def fit(M,cols): X=np.column_stack([np.ones(len(M))]+[M[c].values for c in cols]); return np.linalg.lstsq(X,M.up.values,rcond=None)[0]
def H2(M,cols,lab):
    m=M.dropna(subset=cols); b=fit(m,cols); G=m.genus.unique(); ix={k:np.where(m.genus==k)[0] for k in G}; B=[]
    while len(B)<4999:
        s=m.iloc[np.concatenate([ix[k] for k in rng.choice(G,len(G))])]
        if s.old.nunique()==2: B.append(fit(s,cols))
    B=np.array(B); print(f'{lab:44s} n {len(m)} '+' '.join(f'{c} {100*b[i+1]:+.1f} [{100*np.percentile(B[:,i+1],2.5):+.1f},{100*np.percentile(B[:,i+1],97.5):+.1f}]' for i,c in enumerate(cols))); z=B[:,1]; return 2*min((1+(z<=0).sum()),(1+(z>=0).sum()))/(len(z)+1)
print('\n## H2 upper share in points, Old minus New'); C=M.dropna(subset=['finger','mass']); H2(C,['old'],'Old World, same species, unadjusted'); p2=H2(C,['old','finger','mass'],'Old World, finger and mass adjusted'); H2(C,['old','finger'],'finger only'); H2(C,['old','mass'],'mass only'); H2(M,['old'],'all species')
for w,h in C.groupby('world'): from scipy.stats import spearmanr; print(w,'finger ratio against height inside the family: rho %.2f P %.3f n %d'%(*spearmanr(h.finger,h.up),len(h)))
# equal hands: nearest New World species in finger ratio and mass
sd=C[['finger','mass']].std(); W_=C[C.world=='New']; d=[]
for _,r in C[C.world=='Old'].iterrows(): k=(((W_[['finger','mass']]-r[['finger','mass']].astype(float))/sd)**2).sum(axis=1).astype(float).nsmallest(3).index; d.append((r.key,r.up,W_.loc[k].up.mean()))
d=pd.DataFrame(d,columns='old up matched'.split()); print('matched to the 3 nearest hands: Old %.2f against New %.2f, higher in %d of %d'%(d.up.mean(),d.matched.mean(),(d.up>d.matched).sum(),len(d)))
# H3 echolocating bats in the same nets
print('\n## H3 same nets'); R=[]
for (w,fo),h in D[D.n>=3].groupby(['world','forest']):
    a_,b_=h[h.plant].up,h[h.echo].up
    if len(a_)>=2 and len(b_)>=2: R.append((w,fo,a_.mean(),b_.mean(),len(a_),len(b_)))
R=pd.DataFrame(R,columns='world forest plant_eaters others k1 k2'.split()); R['gap']=R.plant_eaters-R.others; print(R.round(2).to_string()); x,y=R[R.world=='Old'].gap.values,R[R.world=='New'].gap.values
if len(x): print('gap Old %.2f New %.2f difference %.2f'%(x.mean(),y.mean(),x.mean()-y.mean()))
p=sorted([p1,p2]); print('\nMAIN Holm H1 P %.4f H2 P %.4f ->'%(p1,p2),[min(1,2*p[0]),min(1,max(2*p[0],p[1]))])
