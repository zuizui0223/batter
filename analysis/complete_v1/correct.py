"""python3 correct.py : Holm over every association with height tested on the completed table, and the count of sites"""
import numpy as np,pandas as pd
F=pd.read_csv('results/final.csv'); R=pd.read_csv('results/recomputed.csv'); N=pd.read_csv('results/new_tests.csv')
a=F[F.result.isin(['order, captures','order, recordings','bone, all families, levels 1-3','voice, insect-eater recordings','tree fruit, fruit-eaters','position, fruit-eaters minus gleaners','position, other fruit-eaters minus Carollia and Rhinophylla'])].assign(p=lambda d:d[['p_shuffle','p_tree']].max(axis=1))[['result','p']]
b=R[(R.table=='complete')&~R.result.str.startswith(('order','bone, all','bone, Phyll','bone, without','bone, insect','bone, Europe','bone, Old','bone, Vesp','voice, insect'))].assign(p=lambda d:d[['p_shuffle','p_tree']].max(axis=1))[['result','p']]
c=N[N.main=='main'].rename(columns=dict(test='result'))[['result','p']]
T=pd.concat([a,b,c],ignore_index=True).sort_values('p').reset_index(drop=True); T['holm']=np.minimum(1,np.maximum.accumulate(T.p.values*np.arange(len(T),0,-1))); T.to_csv('results/holm_all.csv',index=False); print(len(T)); print(T.head(12).round(4).to_string())
S=pd.read_csv('inputs/surveys.csv'); S=S[S.landscape_id!='Greensboro']; g=S.groupby(['landscape_id','method','panel_id']).size(); ok=g[g>=4].reset_index(); u=set(ok.landscape_id)|{'La_Selva','Tiputini'}; print('sites used',len(u),'capture',len(set(ok[ok.method=='capture'].landscape_id)|{'La_Selva','Tiputini'}),'recording',ok[ok.method=='acoustic'].landscape_id.nunique())
print('species',S[S.method=='capture'].taxon_key.nunique(),S[S.method=='acoustic'].taxon_key.nunique(),'records',S[S.method=='capture'].n.sum(),S[S.method=='acoustic'].n.sum())
def un(c,lev=4):
    d=S.dropna(subset=[c]); d=d[d.bone_level<=lev] if c=='bone' else d; k=d.groupby(['landscape_id','method','panel_id']).size(); return set(k[k>=4].reset_index().landscape_id)
bo=un('bone')|{'La_Selva','Tiputini'}; vo=set(S[(S.method=='acoustic')].dropna(subset=['voice']).groupby('landscape_id').size().loc[lambda x:x>=4].index); print('bone',len(bo&u),'voice',len(vo),'both',sorted(bo&vo),'only voice',sorted(vo-bo),'neither',sorted(u-bo-vo))
