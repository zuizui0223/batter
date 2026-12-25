"""python3 export.py <v9 sqlite> <dir with the three v16 Kilimanjaro csv files, prefixed kili_>"""
import sqlite3,sys,numpy as np,pandas as pd
db=sqlite3.connect(f'file:{sys.argv[1]}?mode=ro',uri=True); K=sys.argv[2]
b=pd.read_sql('select plot,layer,taxon_original,count from exp_cistrone_bat_native',db); s=pd.read_sql('select plot,layer,open_percent from exp_cistrone_stratum',db); h=pd.read_sql('select plot,stand_tree_height_m from exp_cistrone_stand',db)
b.pivot_table(index=['plot','taxon_original'],columns='layer',values='count',aggfunc='sum').reset_index().to_csv('inputs/apennines_bats.csv',index=False)
o=s.pivot(index='plot',columns='layer',values='open_percent').rename(columns={'ground':'open_ground','canopy':'open_canopy'}); o['open']=o.mean(axis=1); o.join(h.set_index('plot')).reset_index().to_csv('inputs/apennines_plots.csv',index=False)
p=pd.read_csv(f'{K}/kili_00_plot_data.csv'); p[['plot','habitat','elev','cClosure','cHeight','vegHet']].to_csv('inputs/kilimanjaro_plots.csv',index=False)
c=pd.read_csv(f'{K}/kili_02_bat_community_data.csv',sep=';'); c.drop(columns='Taxonomic_unit').melt('Sonotype',var_name='plot',value_name='activity').to_csv('inputs/kilimanjaro_bats.csv',index=False)
t=pd.read_csv(f'{K}/kili_01_bat_trait_data.csv',sep=';'); t['lr']=np.log(t['3rd']/t['5th'])
key={'Sono1':'neoromicia_nana','Sono2':'scotoecus_hindei','Sono3':'pipistrellus_hesperidus','Sono4':'scotophilus_dinganii','Sono7':'miniopterus_natalensis','Sono8':'myotis_bocagii','SonoA':'otomops_martiensseni','SonoB':'tadarida_aegyptiaca','SonoC':'chaerephon_pumilus','SonoE1':'coleura_afra','SonoN1':'nycteris_thebaica'}
fam={'Sono7':'Miniopteridae','SonoA':'Molossidae','SonoB':'Molossidae','SonoC':'Molossidae','SonoE1':'Emballonuridae','SonoN1':'Nycteridae'}
w=pd.read_csv('/home/claude/band/species_traits.csv').set_index('current_key'); t['taxon_key']=t.Sonotype.map(key); t=t[t.taxon_key.notna()].copy(); t['family']=t.Sonotype.map(fam).fillna('Vespertilionidae')
t['peak_khz']=t.taxon_key.map(w.pf_any); t.loc[t.Sonotype=='Sono3','peak_khz']=w.pf_any[['pipistrellus_hesperidus','pipistrellus_rueppellii']].mean(); t['band_khz']=t.taxon_key.map(w.band)
t[['Sonotype','Taxonomic_unit','taxon_key','family','lr','peak_khz','band_khz']].to_csv('inputs/kilimanjaro_traits.csv',index=False); print(t[['Sonotype','taxon_key','family','lr','peak_khz','band_khz']].round(3).to_string())
