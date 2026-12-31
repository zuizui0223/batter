"""python3 vegetation.py : are calls tied to open vegetation or only to rain? tree cover, canopy height and leaf area from analysis/global_vegetation_niche_v1 (PR 196, commit a6e191b1), on the scale of run.py (added 2026-12-30)"""
src=open('run.py').read().split("if __name__=='__main__':")[0]; exec(src)
g=pd.read_csv('inputs/vegetation_196.csv').set_index('accepted_key'); ok=(g.overlap>=10)&(g.coverage>=.5); g=g[ok]
base=list(N_.columns); N_['few_trees']=-g.trees; N_['low_canopy']=-g.height; N_['few_leaves']=-g.lai; N_['dry']=-N_.rain.where(N_.index.isin(g.index))
def res(a,b):
    q=pd.concat([N_[a],N_[b],U.family],axis=1).dropna(); q.columns=['a','b','f']; ra=q.groupby('f').a.rank(pct=True)-.5; rb=q.groupby('f').b.rank(pct=True)-.5; s=rb.groupby(q.f).transform(lambda x:(x*x).sum()); c_=(ra*rb).groupby(q.f).transform('sum')/s.where(s>0); return ra-rb*c_
for a in('few_trees','low_canopy','few_leaves'): N_[a+'|dry']=res(a,'dry'); N_['dry|'+a]=res('dry',a)
N_['dry|cold']=res('dry','cold_winter')
DOM={'vegetation':['few_trees','low_canopy','few_leaves'],'rain':['dry'],'vegetation, rain held equal':['few_trees|dry','low_canopy|dry','few_leaves|dry'],'rain, vegetation held equal':['dry|few_trees','dry|low_canopy','dry|few_leaves']}
TRN=['voice_low','voice_long','finger']; A,B=matrix(U); pd.set_option('display.width',250); print(A[['trait','axis','rho','species','strata','positive','P_shuffle','P_tree']].round(4).to_string()); print(B.round(4).to_string()); A.to_csv('results/vegetation.csv',index=False)
S=U.dropna(subset=['voice_low','finger']).index.intersection(g.index); V=U.loc[S]; print('\nsame species with calls and finger ratio',len(S)); A2,_=matrix(V,1999); print(A2[A2.axis.isin(['few_trees','low_canopy','dry'])][['trait','axis','rho','species','P_shuffle','P_tree']].round(4).to_string())
print('correlation of rain and tree cover across species %.2f'%pd.concat([N_.dry,N_.few_trees],axis=1).dropna().corr(method='spearman').iloc[0,1])
