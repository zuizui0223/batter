"""python3 more.py > results/more.txt : steady pairs, and whether the floor a species flies on is the height of the trees it eats from"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); from scipy.stats import spearmanr,rankdata,binom
S=pd.read_csv('results/species.csv',index_col=0); Q=pd.read_csv('results/pairs.csv.gz'); A=pd.read_csv('../macro_vertical_food_v1/results/bats_only_species_added.csv').set_index('consumer'); rng=np.random.default_rng(8)
Q=Q[Q.raw.abs()>1e-9]; Q['x']=np.where(Q.a<Q.b,Q.raw,-Q.raw); G=Q.groupby('pair').agg(n=('forest','nunique'),top=('x',lambda v:(v>0).sum()),gap=('x','mean'),fa=('fa','first'),fb=('fb','first'))
for k in(4,6,8,10):
    g=G[G.n>=k]; c=np.maximum(g.top,g.n-g.top); exp=np.mean([2*0.5**n for n in g.n]); print('pairs met in %d+ forests: %d; always the same one on top %d (%.0f%%; coin tosses would give %.0f%%); average steadiness %.0f%%; typical gap %.0f points'%(k,len(g),(c==g.n).sum(),100*(c==g.n).mean(),100*exp,100*(c/g.n).mean(),100*g.gap.abs().median()))
    s=g[g.fa==g.fb]; c=np.maximum(s.top,s.n-s.top); print('    same food: %d pairs, always %d (%.0f%%)'%(len(s),(c==s.n).sum(),100*(c==s.n).mean()))
g=G.loc['artibeus_lituratus|carollia_perspicillata']; print('A. lituratus above C. perspicillata in %d of %d forests, mean gap %.0f points'%(g.top,g.n,100*g.gap))
# floor flown on and height of food plants: two sources
M=S.join(A[['value','plants']],how='inner').dropna(subset=['value']); M=M[M.food.isin(['fruit','nectar'])]; M['m']=np.exp(M.value)
def sp(h): return spearmanr(h.up,h.value)
for lab,h in(('New World',M[M.fam=='Phyllostomidae']),('Old World',M[M.fam=='Pteropodidae']),('New World, 2+ forests',M[(M.fam=='Phyllostomidae')&(M.forests>=2)]),('New World, 2+ forests and 5+ plants',M[(M.fam=='Phyllostomidae')&(M.forests>=2)&(M.plants>=5)])):
    r,p=sp(h); ge=h.index.str.split('_').str[0]; u=ge.unique(); b=[sp(h.iloc[np.concatenate([np.where(ge==c)[0] for c in rng.choice(u,len(u))])])[0] for _ in range(3000)]; print('%-38s species %d rho %.2f [%.2f,%.2f] P %.4f'%(lab,len(h),r,*np.nanpercentile(b,[2.5,97.5]),p))
n=M[(M.fam=='Phyllostomidae')]; n=n.assign(third=pd.qcut(n.up,3,labels=['lower floor','middle','upper floor'])); print(n.groupby('third',observed=True).m.agg(['median','count']).round(1).to_string())
print(M.loc[[k for k in('carollia_perspicillata','carollia_brevicauda','carollia_castanea','sturnira_lilium','artibeus_lituratus','artibeus_planirostris','artibeus_obscurus','chiroderma_villosum','dermanura_gnomus','rhinophylla_pumilio','uroderma_bilobatum','platyrrhinus_helleri','glossophaga_soricina') if k in M.index],['up','forests','m','plants','finger']].round(2).to_string())
