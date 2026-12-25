"""Provisional: finger ratios that were on hold in other branches (CT single specimens, some subadult; 1888-1999 specimen tables)."""
import sys
s=open('run_more.py').read().split("O=[]\ndef go")[0]; sys.argv=['x',__import__('os').environ.get('BATTER_DB','batter_vertical_integrated_v9.sqlite')]; exec(s)
A=dict(rousettus_aegyptiacus=1.454055,cynopterus_luzoniensis=1.356421,megaerops_ecaudatus=1.370983,balionycteris_maculata=1.344793,hipposideros_ruber=1.274376,nanonycteris_veldkampi=1.366587,micropteropus_pusillus=870.1/654.7,epomops_buettikoferi=188/143)      # adult
B=dict(ptenochirus_jagorii=1.338631,rousettus_amplexicaudatus=1.342793,haplonycteris_fischeri=1.376235,scotonycteris_zenkeri=1.388172,myonycteris_angolensis=1.358618,lissonycteris_angolensis=1.358618,epomophorus_wahlbergi=1.437432,myonycteris_torquata=107/80)  # subadult CT, or proxy
o=pd.read_sql("select landscape_id,panel_id,layer_native,concept_key k,sum(count) n from int_layer_obs where concept_key is not null and source_id in('B:tanshi2021','Bb:duco2023','B:francis_Kuala_Lompat','B:francis_Sepilok','Bb:simandou_bounds','Bb:mulanje_fruit') and layer_native!='harp' group by 1,2,3,4",db)
o['L']=o.layer_native.isin(['canopy','upper','subcanopy']); p=o.pivot_table(index=['landscape_id','k'],columns='L',values='n',aggfunc='sum').fillna(0).reset_index(); p.columns=['landscape_id','taxon_key','lower','upper']; p['n']=p.lower+p.upper; p=p[p.n>=5]; p['q']=p.upper/p.n; p['panel_id']=p.landscape_id
ow=pd.concat([cm.ca[cm.ca.landscape_id.isin(['Makiling','Palanan','Polillo_Sibulan','Tai'])][['landscape_id','panel_id','taxon_key','q','n']],p])
for k in ow.taxon_key.unique():
    if k not in SP.index: SP.loc[k]=np.nan
print('checks: effort-corrected and raw order agree inside a panel by construction')
for nm,add in(('adult only',A),('adult + held values',{**A,**B})):
    S0=SP.lr.copy()
    for k,v in add.items():
        if k in SP.index and not np.isfinite(SP.lr[k]): SP.loc[k,'lr']=np.log(v)
    d=ow[ow.taxon_key.map(SP.lr).notna()]; print(nm,d.groupby('landscape_id').taxon_key.nunique().to_dict())
    for mn in (4,):
        try:
            r=effect(ow,'lr',nm,'',minn=mn); print('  rho %.2f [%.2f,%.2f] forests %d positive %d species %d P %.3f/%.3f %s'%(r['rho'],r['lo'],r['hi'],r['forests'],r['positive'],r['species'],r['p_shuffle'],r['p_tree'],r['forest_rho']))
        except Exception as e: print('  none',type(e).__name__)
    SP['lr']=S0
