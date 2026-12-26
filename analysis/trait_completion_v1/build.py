from pathlib import Path
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent; R=O.parents[1]; D=R/'database/tables'
def read(n):return pd.read_csv(D/(n+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key');S=read('species').set_index('accepted_key')
B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
U=pd.DataFrame({'finger':T.digit3_over_digit5.where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])),'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda x:x>0)
A=read('forest_species');A=A[~A.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~A.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012')&A.value_kind.str.startswith('share')&A.method.isin(['capture','acoustic'])]
A=A.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index()
obs=set(A.loc[A.center.between(0,1)&(A.n>=10),'accepted_key'])
obs|=set(pd.read_csv(R/'analysis/niche_three_traits_v1/multilayer_profiles.csv').key)
V=pd.read_csv(O/'source_values.csv');V['status']='not_used'
C=[];overlay=[]
def audit(tier):
    for label,keys in [('all',U.index),('observed',U.index.intersection(obs))]:
        keys=keys[S.family.reindex(keys).ne('Pteropodidae')]
        Q=U.loc[keys]
        C.append([tier,label,len(Q),*Q.notna().sum(),len(Q.dropna())])
audit('baseline')
for tier in ['direct','context']:
    for i,v in V[V.tier==tier].iterrows():
        if v.key not in U.index:V.loc[i,'status']='unmatched';continue
        if 'excluded from overlay' in v.context:V.loc[i,'status']='taxonomy_excluded';continue
        if S.loc[v.key,'family']=='Pteropodidae' and v.trait!='finger':V.loc[i,'status']='structural';continue
        if pd.notna(U.loc[v.key,v.trait]):V.loc[i,'status']='existing';continue
        U.loc[v.key,v.trait]=v.value;V.loc[i,'status']='filled';overlay.append(i)
    audit(tier);U.to_csv(O/(tier+'_traits.csv'))
V.to_csv(O/'source_audit.csv',index=False);V.loc[overlay].to_csv(O/'trait_overlay.csv',index=False)
pd.DataFrame(C,columns=['tier','scope','species','finger','peak','band','mass','complete']).to_csv(O/'trait_coverage.csv',index=False)
