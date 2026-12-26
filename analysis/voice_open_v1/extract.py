"""python3 extract.py <BatVerticalDB.sqlite> : the openness of each species in the unused regions, and the voice values. Written before the test."""
import sys,sqlite3,numpy as np,pandas as pd; from scipy.stats import spearmanr
d=sqlite3.connect(sys.argv[1]); q=lambda s:pd.read_sql(s,d); O=[]; EXC={'EPT','MYO','NYC','PLE'}
# Cansiglio: paired inside eight places; nights = dates with any recording in that plot
e=q("select site,condition,date,name_original,accepted_key from acoustic_events where dataset='Cansiglio' and condition in('GAP','P1','P2')"); e['site']=e.site.str.replace('Cansiglio ',''); nights=e.groupby(['site','condition']).date.nunique(); s=e[~e.name_original.isin(EXC)&e.accepted_key.notna()]; c=s.groupby(['accepted_key','site','condition']).size().unstack(fill_value=0).reindex(columns=['GAP','P1','P2'],fill_value=0)
B=sorted(e.site.unique())
for k in sorted(s.accepted_key.unique()):
    r=[]; n=0
    for b in B:
        v=c.loc[(k,b)] if (k,b) in c.index else pd.Series(0,index=['GAP','P1','P2']); n+=v.sum()
        if v.sum()==0: continue
        rt=[v[x]/nights[(b,x)] for x in('GAP','P1','P2')]; m=np.mean([nights[(b,x)] for x in('GAP','P1','P2')]); r.append(np.log(rt[0]+.5/m)-np.log((rt[1]+rt[2])/2+.5/m))
    O.append(dict(region='Cansiglio',key=k,label=k,n=int(n),y=np.mean(r),places=len(r)))
# Germany, ground recorder, meadow against forest at each lake
G={'Myotis brandtii/mystacinus':['myotis_brandtii','myotis_mystacinus'],'Pipistrellus kuhlii/nathusii':['pipistrellus_kuhlii','pipistrellus_nathusii'],'Plecotus':['plecotus_auritus','plecotus_austriacus'],'Pipistrellus nathusii/kuhlii':['pipistrellus_kuhlii','pipistrellus_nathusii'],'Pipistrellus pygmaeus/Miniopterus schreibersii':['pipistrellus_pygmaeus','miniopterus_schreibersii'],'Plecotus spp.':['plecotus_auritus','plecotus_austriacus'],'Nyctalus spp.':['nyctalus_noctula','nyctalus_leisleri','nyctalus_lasiopterus']}
a=q("select panel,station,name_original,accepted_key,count from layer_records where source_id='K:drone 104 m' and layer='ground'"); a['lake'],a['hab']=a.panel.str.rsplit(' ',n=1).str[0],a.panel.str.rsplit(' ',n=1).str[1]; ns=a.groupby(['lake','hab']).station.nunique()
for nm,h in a.groupby('name_original'):
    if h.accepted_key.isna().all() and nm not in G: continue
    r=[]; n=0
    for l in sorted(a.lake.unique()):
        v={x:h[(h.lake==l)&(h.hab==x)]['count'].sum() for x in('meadow','forest')}; n+=sum(v.values())
        if sum(v.values())>0: r.append(np.log(v['meadow']/ns[(l,'meadow')]+.05)-np.log(v['forest']/ns[(l,'forest')]+.05))
    if r: O.append(dict(region='Germany',key=h.accepted_key.dropna().iloc[0] if h.accepted_key.notna().any() else '+'.join(G[nm]),label=nm,n=int(n),y=np.mean(r),places=len(r)))
# France, published affinities at the small scale
f=q("select accepted_key,trait,avg(value) v from trait_values where trait like 'eurobatrait:%AffinitySmallScale' and accepted_key is not null group by 1,2"); f['t']=f.trait.str.replace('eurobatrait:','').str.replace('AffinitySmallScale',''); p=f.pivot(index='accepted_key',columns='t',values='v')
for k,r in p.iterrows(): O.append(dict(region='France',key=k,label=k,n=np.nan,y=(r.Cropland+r.Grassland)/2-(r.DeciduousForest+r.ConiferousForest)/2,places=np.nan))
# Cevennes, 42 stands
u=q("select variable,site,value from forest_structure where variable='canOpenness'").set_index('site').value
for m,w in(('10 %','Cevennes'),('50 %','Cevennes, 50 %')):
    b=q("select site,name_original,accepted_key,sum(value) v from community where dataset like 'Cevennes%' and method like '%up to "+m+"%' group by 1,2")
    for nm,h in b.groupby('name_original'):
        h=h.set_index('site').v; k=h.index.intersection(u.index); O.append(dict(region=w,key='+'.join(G[nm]) if nm in G else b[b.name_original==nm].accepted_key.iloc[0],label=nm,n=int(h.sum()),y=spearmanr(h[k],u[k])[0],places=len(k)))
O=pd.DataFrame(O); O.to_csv('inputs/openness_new.csv',index=False); print(O.groupby('region').size())
T=q("select t.accepted_key,t.peak_frequency_khz peak,t.call_bandwidth_khz band,t.call_duration_ms dur,t.mass_g mass,t.digit3_over_digit5 finger,t.wing_loading_N_m2 wl,t.aspect_ratio ar,s.family from traits t join species s using(accepted_key) where s.accepted_key is not null"); T.to_csv('inputs/traits.csv',index=False)
g=q("select accepted_key,trait,value from trait_values where source like 'EuroBaTrait%' and trait in('call_bandwidth_khz','peak_frequency_khz','call_duration_ms') and accepted_key is not null").groupby(['accepted_key','trait']).value.median().unstack().reset_index(); g.to_csv('inputs/traits_eurobatrait.csv',index=False)
c=q("select accepted_key,attribute,value from foraging where attribute like 'eurobatrait: CriticalFeeding%' and accepted_key is not null"); c['attribute']=c.attribute.str.replace('eurobatrait: CriticalFeedingAreas',''); c.pivot_table(index='accepted_key',columns='attribute',values='value',aggfunc='first').to_csv('inputs/eurobats_areas.csv')
