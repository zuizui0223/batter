"""build.py BASE.sqlite EXTRA_DIR COMPLETE_DIR V23_SCRIPT OUT_DIR : merge every source table held in the batter repository into a few themed tables."""
import sys,re,json,gzip,io,base64,zipfile,sqlite3,pathlib,numpy as np,pandas as pd,warnings; warnings.simplefilter('ignore')
base,EX,CO,V23,OUT=map(pathlib.Path,sys.argv[1:6]); (OUT/'tables').mkdir(parents=True,exist_ok=True); d=sqlite3.connect(f'file:{base}?mode=ro',uri=True)
Q=lambda t:pd.read_sql_query(f'select * from "{t}"',d); X=lambda n:pd.read_csv(EX/f'{n}.csv',low_memory=False); num=lambda s:pd.to_numeric(s,errors='coerce'); MAP=[]
def used(table,where,note=''): MAP.append((table,where,note))
key=lambda x:None if x is None or (isinstance(x,float) and np.isnan(x)) else re.sub(r'[\s._]+','_',str(x).strip().lower()).strip('_')
# ---- names
mdd=Q('int_mdd_chiroptera_species_v11'); syn=Q('int_mdd_chiroptera_synonyms_v11'); ACC=set(mdd.mdd_key); cur=dict(Q('int_species_current')[['concept_key','current_key']].dropna().values)
SY={}
for a,b in zip(syn.original_key,syn.MDD_species):
    if isinstance(a,str): SY.setdefault(a,set()).add(key(b))
ep={}
for k,f in zip(mdd.mdd_key,mdd.family): ep.setdefault(re.sub(r'(us|um|a|is|e|i|ii|os|on)$','',k.split('_',1)[1]),set()).add(k)
MAN=dict(alionoctula_javanica='pipistrellus_javanicus',molossus_ater='molossus_rufus',eidolon_hehum='eidolon_helvum',glossophaga_commisarisi='glossophaga_commissarisi',rhinolophus_altilolus='rhinolophus_alticolus',eumops_absrasus='cynomops_abrasus',mesophylla_maconelli='mesophylla_macconnelli',miniopterus_screibersii='miniopterus_schreibersii',demanura_cinerea='dermanura_cinerea',vampiressa_bidens='vampyriscus_bidens',vampyressa_pussila='vampyressa_pusilla',hipposideros_pendelburyi='hipposideros_pendleburyi',artibeus_jamaicensis_sensu_2005='artibeus_jamaicensis',sturnira_lilium_sensu_2005='sturnira_lilium',myodau='myotis_daubentonii',artibeus_phaeotis='dermanura_phaeotis',artibeus_watsoni='dermanura_watsoni',artibeus_anderseni='dermanura_anderseni',artibeus_cinereus='dermanura_cinerea',artibeus_gnomus='dermanura_gnoma',artibeus_glaucus='dermanura_glauca',artibeus_toltecus='dermanura_tolteca',tonatia_silvicola='lophostoma_silvicola',lophostoma_silvicolum='lophostoma_silvicola',tonatia_carrikeri='lophostoma_carrikeri',tonatia_brasiliense='lophostoma_brasiliense',mimon_crenulatum='gardnerycteris_crenulata',gardnerycteris_crenulatum='gardnerycteris_crenulata',vampyressa_bidens='vampyriscus_bidens',vampyressa_brocki='vampyriscus_brocki',vampyressa_nymphaea='vampyriscus_nymphaea',pteronotus_parnelli='pteronotus_parnellii',lissonycteris_angolensis='myonycteris_angolensis',ptenochirus_jagorii='ptenochirus_jagori',ptenochirus_jagori='ptenochirus_jagori',myotis_daubentoni='myotis_daubentonii',eptesicus_nilssonii='cnephaeus_nilssonii',eptesicus_serotinus='cnephaeus_serotinus',peropteryx_trinitatus='peropteryx_trinitatis')
RES={}
def acc(name):
    k=key(name)
    if k is None: return None,'no name'
    if k in RES: return RES[k]
    r=None
    if k in ACC: r=(k,'accepted name')
    elif k in MAN and MAN[k] in ACC: r=(MAN[k],'reviewed synonym')
    elif k in cur and cur[k] in ACC: r=(cur[k],'database concept')
    else:
        s={x for x in SY.get(k,()) if x in ACC}
        if len(s)==1: r=(next(iter(s)),'unique historical synonym')
        elif k.count('_')==1:
            g,e=k.split('_'); c=ep.get(re.sub(r'(us|um|a|is|e|i|ii|os|on)$','',e),set()); same=[x for x in c if x.split('_')[0]==g]
            gs={x.split('_')[0] for x in ACC}
            if len(same)==1: r=(same[0],'spelling variant')
            elif g not in gs and len(c)==1: r=(next(iter(c)),'unique epithet, genus not in use')
    RES[k]=r or (None,'unresolved'); return RES[k]
A=lambda s:[acc(x)[0] for x in s]
# ---- layer records
L=Q('int_layer_obs'); rc=Q('int_representation_choice').set_index('source_id'); src=Q('int_source')
lay=pd.DataFrame(dict(source_id=L.source_id,landscape_id=L.landscape_id,panel=L.panel_id,station=L.station,period=L.period,method=L.method.fillna(L.source_id.map(src.set_index('source_id').method)),name_original=L.taxon_original,concept_key=L.concept_key,layer=L.layer_native,layer_rank=L.layer_rank,n_layers=L.n_layers,layer_rel=L.layer_rel,height_lo_m=L.height_lo_m,height_hi_m=L.height_hi_m,count=L['count'],count_lo=L.count_lo,count_hi=L.count_hi,proportion=L.proportion,rate=L.rate,presence=L.presence,effort=L.effort,effort_unit=L.effort_unit,tier=L.tier,primary_representation=L.source_id.map(rc.in_default_v9).fillna(1).astype(int),origin_table=L.origin_table))
n=Q('int_new_forest_observations_v22'); lay=pd.concat([lay,pd.DataFrame(dict(source_id='N:'+n.landscape,landscape_id=n.landscape,panel='pooled',method=np.where(n.landscape=='Limousin','acoustic','capture'),name_original=n.taxon,layer=n.layer,layer_rank=(n.layer=='upper').astype(int),n_layers=2,layer_rel=(n.layer=='upper').astype(float),count=np.where(n.unit.str.contains('percent'),np.nan,n.value),proportion=np.where(n.unit.str.contains('percent'),n.value/100,np.nan),primary_representation=1,tier='rank',origin_table='int_new_forest_observations_v22'))])
t=V23.read_text(); taxa=eval(re.search(r'taxa=(\[.*?\])',t,re.S)[1]); sites=eval(re.search(r'sites=(\[.*?\)\])',t,re.S)[1]); g=[]
for site,up,lo,tot in sites:
    U,W=[{int(i,16) for i in s} for s in(up,lo)]; assert len(U|W)==tot
    for ly,q in(('upper',U),('lower',W)):
        for i,x in enumerate(taxa): g.append(dict(source_id='N:Guadeloupe',landscape_id='Guadeloupe',panel=site,method='acoustic',name_original=x,layer=ly,layer_rank=int(ly=='upper'),n_layers=2,layer_rel=float(ly=='upper'),presence=int(i in q),primary_representation=1,tier='detection',origin_table='int_guadeloupe_detection_v23'))
lay=pd.concat([lay,pd.DataFrame(g)]); a=Q('int_vertical_auxiliary_v14'); lay=pd.concat([lay,pd.DataFrame(dict(source_id='N:one-sided vouchers',landscape_id=a.site,panel='pooled',method='capture',name_original=a.species,layer=a.layer,count=a['count'],primary_representation=0,tier='one layer only',origin_table='int_vertical_auxiliary_v14'))],ignore_index=True)
a=Q('v6_botelho_native'); lay=pd.concat([lay,pd.DataFrame(dict(source_id='F:Claudio2020 by net type',landscape_id=a.landscape_id,panel='pooled',method='capture',name_original=a.taxon_original,layer=a.method,height_lo_m=num(a.height_min_m),height_hi_m=num(a.height_max_m),count=num(a['count']),effort=num(a.effort),effort_unit=a.effort_unit,primary_representation=0,tier='finer layers of a survey already counted',origin_table='v6_botelho_native'))],ignore_index=True); used('v6_botelho_native','layer_records','finer layers, not the main representation')
a=Q('v4_tai_native'); lay=pd.concat([lay,pd.DataFrame(dict(source_id='F:Henry2004 by year',landscape_id=a.landscape_id,panel='pooled',period=a.year.astype(str),method='capture',name_original=a.taxon_original,layer=a.layer,count=num(a['count']),effort=num(a.effort_m2h),effort_unit='m2h',primary_representation=0,tier='finer layers of a survey already counted',origin_table='v4_tai_native'))],ignore_index=True); used('v4_tai_native','layer_records','by year, not the main representation')
a=Q('int_mbam_method_counts_v7'); lay=pd.concat([lay,pd.DataFrame(dict(source_id='N:Mbam Minkom',landscape_id='Mbam Minkom',panel=a.camp,period=a.year.astype(str),method='capture',name_original=a.source_taxon,layer=a.method,count=num(a['count']),primary_representation=0,tier='species with layer named in the text, zeros unknown',origin_table='int_mbam_method_counts_v7'))],ignore_index=True); used('int_mbam_method_counts_v7','layer_records','zeros unknown, not paired')
a=Q('int_mbam_net_observations_v20'); lay=pd.concat([lay,pd.DataFrame(dict(source_id='N:Mbam Minkom',landscape_id='Mbam Minkom',panel=a.camp.astype(str),period=a.year.astype(str),method='capture',name_original=a.taxon_original,layer=a.net_context,count=num(a.number),primary_representation=0,tier='species with layer named in the text, zeros unknown',origin_table='int_mbam_net_observations_v20'))],ignore_index=True); used('int_mbam_net_observations_v20','layer_records','zeros unknown, not paired')
q=lay.concept_key.fillna(lay.name_original); lay['accepted_key']=A(q); lay.insert(0,'record_id',range(1,len(lay)+1))
for x in('int_layer_obs','int_new_forest_observations_v22','int_vertical_auxiliary_v14','int_representation_choice'): used(x,'layer_records')
# ---- analysis-ready forest by species
S=pd.read_csv(CO/'inputs/surveys.csv'); I=pd.read_csv(CO/'inputs/isotope_heights.csv'); I['r']=I.groupby(['forest','season']).capture_m.rank(pct=True); J=I.groupby(['forest','species']).agg(q=('r','mean'),n=('tissue_n','sum')).reset_index()
fs=pd.concat([pd.DataFrame(dict(landscape_id=S.landscape_id,panel=S.panel_id,method=S.method,analysis_name=S.taxon_key,name_original=S.name_in_source,records=S.n,upper_share=S.q,value_kind='share of records in the upper layer, corrected for effort where known',origin=S.origin)),pd.DataFrame(dict(landscape_id=J.forest,panel=J.forest,method='capture',analysis_name=J.species,name_original=J.species,records=J.n,upper_share=J.q,value_kind='rank of mean capture height within season',origin='Rex et al. 2011'))],ignore_index=True); fs['accepted_key']=A(fs.analysis_name)
# ---- hourly activity in two layers and passes with feeding calls
h=X('paired_windows'); h=h.rename(columns=dict(low='lower_passes',high='upper_passes',buzz_low='lower_feeding',buzz_high='upper_feeding')); h['accepted_key']=A(h.species); used('extra:paired_windows','layer_hourly')
p=X('pass_features')[['landscape','site','layer','night','file','species','buzz','seconds']]; code={'sacbil':'saccopteryx_bilineata','saclep':'saccopteryx_leptura','permac':'peropteryx_macrotis','perkap':'peropteryx_kappleri','corbre':'cormura_brevirostris','cenmax':'centronycteris_maximiliani','sacgym':'saccopteryx_gymnura','pertri':'peropteryx_trinitatis','molmol':'molossus_molossus','molruf':'molossus_rufus','ptealb':'pteronotus_alitonus','pteali':'pteronotus_alitonus','pterub':'pteronotus_rubiginosus','ptegym':'pteronotus_gymnonotus','myorip':'myotis_riparius'}; p['name']=p.species.map(code).fillna(p.species); p['accepted_key']=A(p.name); used('extra:pass_features','feeding_passes'); used('extra:marker_pass_features','feeding_passes','subset of pass_features with insect counts, not repeated')
# ---- heights in metres
H=[]; f=Q('int_flight_positions'); H.append(pd.DataFrame(dict(kind='3-D flight position',landscape_id='France, microphone array (int_flight_positions)',site=f.site,date=f.date,time=f.time,track=f.track,name_original=f.concept_key.fillna(f.taxon_code),height_m=f.z_m,height_lo_m=f.z_lo_m,height_hi_m=f.z_hi_m,x_m=f.x_m,y_m=f.y_m,n=1,source='int_flight_positions'))); used('int_flight_positions','heights')
for c,k in(('food_m','height of the food source from carbon isotopes'),('capture_m','mean capture height')): H.append(pd.DataFrame(dict(kind=k,landscape_id=I.forest,site=I.forest,date=I.season,name_original=I.species,height_m=I[c],n=I.tissue_n,source='Rex et al. 2011, doi:10.1017/S0266467411000022')))
r=json.load(open(CO/'inputs/VP8_INPUT.json')); rr=pd.DataFrame([x for x in r['roemer'] if x['p'] is not None]); H.append(pd.DataFrame(dict(kind='share of flights at height, 48 masts (median microphone 20 to 50 m)',landscape_id='France and Belgium, 48 masts',site='pooled',name_original=rr.species,share_high=rr.p,n=rr.nFlights,source='Roemer et al. 2019, doi:10.1121/1.5102166')))
o=Q('int_laos_capture_height_v19'); H.append(pd.DataFrame(dict(kind='capture height range',landscape_id=o.landscape,site=o.locality,name_original=o.taxon_original,height_lo_m=num(o.height_lo_m),height_hi_m=num(o.height_hi_m),n=num(o['count']),source=o.source+' '+o.url))); used('int_laos_capture_height_v19','heights')
o=Q('int_field_modes_v8'); H.append(pd.DataFrame(dict(kind='foraging height range seen in the field',landscape_id=o.location,site=o.location,name_original=o.source_taxon,height_lo_m=num(o.height_lo_m),height_hi_m=num(o.height_hi_m),source=o.source_url))); used('int_field_modes_v8','heights')
H=pd.concat(H,ignore_index=True); H['accepted_key']=A(H.name_original)
# ---- trait values
T=[]
def tv(names,trait,val,src,unit='',n=None,stage=None,spec=None,note=None): T.append(pd.DataFrame(dict(name_original=list(names),trait=trait,value=num(pd.Series(list(val))).values,unit=unit,n=n if n is None or np.isscalar(n) else list(n),life_stage=stage if stage is None or isinstance(stage,str) else list(stage),specimen=spec if spec is None else list(spec),source=src if isinstance(src,str) else list(src),note=note if note is None or isinstance(note,str) else list(note))).dropna(subset=['value']))
z=Q('int_trait'); u={'mass_g':'g','forearm_mm':'mm','peak_frequency_khz':'kHz','call_bandwidth_khz':'kHz','call_duration_ms':'ms','digit3_mm':'mm','digit4_mm':'mm','digit5_mm':'mm','wing_loading_N_m2':'N m-2'}; z=z[~z.trait.isin(['raw:temp_mean','raw:temp_sd','raw:lograin_mean','raw:lograin_sd','raw:climate_cells','raw:ratio','raw:n','raw:vouchers'])]; tv(z.concept_key,z.trait.str.replace('raw:','').values,z.value,'batter trait table: '+z.source.astype(str)+' '+z.field.astype(str),unit=z.trait.map(u).fillna('').values,note=z.gate.values); used('int_trait','trait_values','climate summaries and mass ratios filed as raw: are left out')
c=Q('int_castillo_table1_v15')
for a_,b_ in(('FL','forearm_mm'),('LD3','digit3_mm'),('LD4','digit4_mm'),('LD5','digit5_mm')): tv(c.taxon,b_,c[a_],'Castillo-Figueroa 2020, doi:10.6620/ZS.2020.59-60','mm',c.n,'adult',note=c.status)
used('int_castillo_table1_v15','trait_values')
m=Q('int_maki_specimen_traits_v15'); nm=m.Genus+' '+m.Species
for a_,b_,c_ in(('Body weight (g)','mass_g','g'),('Forearm length (mm)','forearm_mm','mm'),('Aspect ratio','aspect_ratio',''),('Wing loading','wing_loading_N_m2','N m-2'),('Relative wing loading','relative_wing_loading',''),('Wing tip shape index','wingtip_shape_index','')): tv(nm,b_,m[a_],'Maki and Fukui 2024, doi:10.6620/ZS.2024.63-36',c_,1,spec=m.ID.astype(str))
used('int_maki_specimen_traits_v15','trait_values'); used('int_maki_species_traits_v15','legacy/old_tables','species means of int_maki_specimen_traits_v15')
m=Q('int_miniopterus_specimen_wing_v18')
for a_,b_ in(('tib','tibia_mm'),('d2m','metacarpal2_mm'),('d3m','metacarpal3_mm'),('d3p1','digit3_phalanx1_mm'),('d3p2','digit3_phalanx2_mm'),('d4m','metacarpal4_mm'),('d5m','metacarpal5_mm')): tv('miniopterus '+m.taxon,b_,m[a_],'Briones et al. 2026, doi:10.5281/zenodo.17613323','mm',1,'adult',m.catno.astype(str),m.country.values)
used('int_miniopterus_specimen_wing_v18','trait_values'); used('int_miniopterus_taxon_wing_v18','legacy/old_tables','species means of the specimen table')
m=Q('int_kikwit_digit_measurement_v21')
for a_,b_ in(('d3_mm','digit3_mm'),('d5_mm','digit5_mm')): tv(m.taxon_original,b_,m[a_],'Van Cakenberghe et al. 1999 (Kikwit)','mm',m.n,'adult',m.record,m.gate)
used('int_kikwit_digit_measurement_v21','trait_values'); used('int_kikwit_species_ratio_v21','legacy/old_tables','ratio of the measurements kept in trait_values')
m=Q('int_bulk_orkney_handwing_v14'); tv(m.voucher_binomial.fillna(m.specimen_taxon),'digit3_over_digit5',m.digit3_over_digit5,'Orkney et al. 2024 (CT), doi:10.5281/zenodo.13742208','ratio',1,m.life_stage,m.specimen_name,m.status); used('int_bulk_orkney_handwing_v14','trait_values')
m=Q('int_kilimanjaro_bat_traits_v16')
for a_,b_,c_ in(('FA','forearm_mm','mm'),('3rd','digit3_mm','mm'),('5th','digit5_mm','mm'),('Body_mass','mass_g','g'),('Tibia','tibia_mm','mm'),('Tail','tail_mm','mm')): tv(m.Taxonomic_unit,b_,m[a_],'Byamungu et al. 2021, doi:10.6084/m9.figshare.14958312',c_,note=m.status)
used('int_kilimanjaro_bat_traits_v16','trait_values')
m=Q('int_regional_digit_source_v15')
for a_,b_ in(('D3','digit3_mm'),('D5','digit5_mm')): tv(m.taxon,b_,m[a_],m.source,'mm',m.n,note=m.status)
used('int_regional_digit_source_v15','trait_values')
m=X('specimens_v41'); tv(m.species,'digit3_mm',m.MC3+m.P31+m.P32+m.P33,'Husson 1962 and museum tables (v41/specimens.csv)','mm',1,spec='table '+m.table.astype(str)+' col '+m.col.astype(str)); tv(m.species,'digit5_mm',m.MC5+m.P51+m.P52,'Husson 1962 and museum tables (v41/specimens.csv)','mm',1,spec='table '+m.table.astype(str)+' col '+m.col.astype(str)); tv(m.species,'forearm_mm',m.FA,'Husson 1962 and museum tables (v41/specimens.csv)','mm',1,spec='table '+m.table.astype(str)+' col '+m.col.astype(str)); used('extra:specimens_v41','trait_values')
m=pd.read_csv(CO/'inputs/rubio2014_annex1.csv')
for a_,b_ in(('FL','forearm_mm'),('D3partial','digit3_without_last_phalanx_mm'),('D5','digit5_mm')): tv(m.species,b_,m[a_],'Rubio 2014, annex 1','mm',m.n)
m=pd.DataFrame(r['roemer'])
for a_,b_,c_ in(('PF','peak_frequency_khz','kHz'),('duration','call_duration_ms','ms'),('BW','call_bandwidth_khz','kHz'),('ARI','aspect_ratio_index',''),('WLI','wing_loading_index',''),('FA','forearm_mm','mm'),('D3','digit3_mm','mm'),('D5','digit5_mm','mm'),('mass','mass_g','g')): tv(m.species,b_,m[a_],'Roemer et al. 2019 table IV, doi:10.1121/1.5102166',c_)
F=pd.read_csv(CO/'../all_families_v1/results/finger_values.csv'); F=F[F.level>1]; tv(F.taxon_key,'digit3_over_digit5',np.exp(F.log_ratio),F.source,'ratio',note='level '+F.level.astype(int).astype(str))
m=Q('int_bulk_phylacine_traits_v11')
for a_,b_,c_,k_ in(('Mass.g','mass_g','g','Mass.Method'),('Diet.Plant','diet_plant_pct','%','Diet.Method'),('Diet.Vertebrate','diet_vertebrate_pct','%','Diet.Method'),('Diet.Invertebrate','diet_invertebrate_pct','%','Diet.Method')): tv(m['Binomial.1.2'],b_,m[a_],'PHYLACINE 1.2, doi:10.1002/ecy.2443',c_,note=m[k_])
used('int_bulk_phylacine_traits_v11','trait_values')
m=Q('int_bulk_elton_diet_mass_v10'); tv(m.Scientific,'mass_g',m['BodyMass-Value'],'EltonTraits 1.0, doi:10.1890/13-1917.1','g',note='level '+m['BodyMass-SpecLevel'].astype(str))
for a_,b_ in(('Diet-Inv','diet_invertebrate_pct'),('Diet-Vend','diet_vert_endo_pct'),('Diet-Vect','diet_vert_ecto_pct'),('Diet-Vfish','diet_fish_pct'),('Diet-Vunk','diet_vert_unknown_pct'),('Diet-Scav','diet_scavenge_pct'),('Diet-Fruit','diet_fruit_pct'),('Diet-Nect','diet_nectar_pct'),('Diet-Seed','diet_seed_pct'),('Diet-PlantO','diet_plantother_pct')): tv(m.Scientific,b_,m[a_],'EltonTraits 1.0, doi:10.1890/13-1917.1','%',note='certainty '+m['Diet-Certainty'].astype(str))
used('int_bulk_elton_diet_mass_v10','trait_values')
m=Q('int_bulk_synurbat_traits_v13')
for a_,b_,c_ in(('adult_mass_g','mass_g','g'),('adult_forearm_length_mm','forearm_mm','mm'),('habitat_breadth_n','habitat_breadth','n'),('upper_elevation_m','upper_elevation_m','m'),('lower_elevation_m','lower_elevation_m','m')): tv(m.species,b_,m[a_],'Betke et al. 2024, doi:10.1016/j.isci.2024.110369',c_)
for tb in('morphology','life_history','reproduction'):
    m=Q(f'int_bulk_afrobat_{tb}_v10')
    for c_ in m.columns[9:]:
        if c_=='name_key': continue
        v=num(m[c_])
        if v.notna().any(): tv(m.SpeciesEpithet,{'BodyMassU_mean':'mass_g','Forearm_LengthU_mean':'forearm_mm'}.get(c_,'afrobat:'+c_),v,'AfroBaT, doi:10.6084/m9.figshare.23587260')
    used(f'int_bulk_afrobat_{tb}_v10','trait_values')
m=X('conenna')
for a_,b_,c_ in(('body.mass','mass_g','g'),('forearm.length','forearm_mm','mm'),('aspect.ratio','aspect_ratio',''),('wing.loading','wing_loading_N_m2','N m-2'),('peak.f','peak_frequency_khz','kHz'),('duration','call_duration_ms','ms')): tv(m.species,b_,m[a_],'Conenna et al. 2021 species table'+(' ref '+m[a_+'_ref'].astype(str) if a_+'_ref' in m else ''),c_)
used('extra:conenna','trait_values')
m=X('ospina_wing'); tv(m.species,'wing_aspect_ratio_photo',m.WAR,'GV10_OSPINA_TABLE1','',m.n_photo); tv(m.species,'relative_wing_loading',m.RWL,'GV10_OSPINA_TABLE1','',m.n_photo)
m=X('landing')
for a_ in('peak_comp_bw','peak_tens_bw','imp_comp_bw_ms','imp_tens_bw_ms'): tv(m.species,'landing_'+a_,m[a_],'GV11_LANDING_TABLE1','body weights',m.n_force)
m=X('speed'); tv(m.literal_taxon_normalized,'flight_speed_ms',m.first_speed_token_ms,'GV12_SPEED_TABLE: '+m.cited_study.astype(str),'m s-1',note=m.context)
m=X('bullen_speed'); tv(m.species,'minimum_flight_speed_ms',m.vmin_individual_ms,'Bullen et al. 2016 table 3','m s-1',m.chamber_N)
m=X('hearing'); tv(m.species,'basilar_membrane_mm',m.basilar_mm,'hearing_sources.csv: '+m.basilar_source.astype(str),'mm'); tv(m.species,'cochlear_turns',m.cochlear_turns,'hearing_sources.csv: '+m.turn_source.astype(str),'n')
m=X('aldridge')
for a_,b_,c_ in(('wing_loading_N_m2','wing_loading_N_m2','N m-2'),('aspect_ratio','aspect_ratio',''),('wingtip_shape_index','wingtip_shape_index',''),('mnd_mean_m','smallest_gap_flown_m','m')): tv(m.species_source,b_,m[a_],'Aldridge and Rautenbach 1987',c_,m.n_morphology)
m=X('free_flight'); tv(m.species,'peak_frequency_khz',m.peak_khz,'free_flight.csv (European response partition)','kHz',m.peak_reference_count); tv(m.species,'call_duration_ms',m.duration_ms,'free_flight.csv (European response partition)','ms',m.duration_reference_count)
m=X('measured_calls')
for a_,b_,c_ in(('sweep_khz','call_bandwidth_khz','kHz'),('peak_khz','peak_frequency_khz','kHz'),('duration_ms','call_duration_ms','ms'),('aspect_ratio','aspect_ratio',''),('mass_g','mass_g','g')): tv(m.species,b_,m[a_],'measured_traits.csv (sister species)',c_)
m=X('rex_tissue'); tv(m.species,'tissue_delta13C_permil',m.delta13C_mean_permil,'Rex et al. 2011, Tiputini','permil',m.n,note=m.season)
for x in('ospina_wing','landing','speed','bullen_speed','hearing','aldridge','free_flight','measured_calls','rex_tissue'): used('extra:'+x,'trait_values')
m=Q('int_mbam_table2_v20'); tv(m.taxon_original,'forearm_mm',m.forearm_mm,'Grunwald et al. 2024, doi:10.3161/15081109ACC2024.26.2.011','mm',m.forearm_n)
T=pd.concat(T,ignore_index=True); T['trait']=T.trait.astype(str); T['accepted_key']=A(T.name_original); T=T.drop_duplicates(['name_original','trait','value','source','specimen','life_stage']).reset_index(drop=True)
# ---- foraging and behaviour evidence
G=[]
def ge(names,attr,val,src): G.append(pd.DataFrame(dict(name_original=list(names),attribute=attr,value=[str(x) if x is not None and x==x else None for x in val],source=src)).dropna(subset=['value']))
g8=Q('int_guild_concept_v8'); ge(g8.concept_key,'foraging group (reviewed)',g8.guild_v8.where(g8.guild_v8!='unknown'),'int_guild_concept_v8'); ge(g8.concept_key,'status of the group',g8.status_v8.where(g8.guild_v8!='unknown'),'int_guild_concept_v8'); used('int_guild_concept_v8','foraging')
CT=pd.read_csv(CO/'inputs/traits.csv'); ge(CT.taxon_key,'foraging group (used in the synthesis)',CT.guild,'complete_v1: '+CT.guild_source.astype(str))
m=Q('int_bulk_synurbat_traits_v13'); ge(m.species,'foraging stratum (coded)',m.foraging_stratum,'Betke et al. 2024'); ge(m.species,'uses human structures as roost',m.Synurbic,'Betke et al. 2024'); used('int_bulk_synurbat_traits_v13','trait_values, foraging')
m=Q('int_species_attribute'); ge(m.concept_key,'foraging stratum (coded)',m.foraging_stratum,m.source); used('int_species_attribute','foraging')
for tb in('feeding_space','feeding_strategy','foraging_habitat','trophic_guild','general_diet'):
    m=Q(f'int_bulk_afrobat_{tb}_v10')
    for c_ in m.columns[9:]:
        if c_!='name_key': v=num(m[c_]); ge(m.SpeciesEpithet,f'{tb}: {c_}',v.where(v>0),'AfroBaT, 2 = typical, 1 = occasional')
    used(f'int_bulk_afrobat_{tb}_v10','foraging')
ge(c.taxon,'guild (UAI open, BAI edge, CAI and CGI clutter)',c.guild,'Castillo-Figueroa 2020'); m=Q('int_maki_guild_source_v15'); ge(m.taxon,'guild',m.guild,'Maki and Fukui 2024: '+m.reference.astype(str)); used('int_maki_guild_source_v15','foraging'); m=X('voss_guild'); ge(m.sp,'guild',m.label,'Voss et al. compilation'); used('extra:voss_guild','foraging'); m=X('ospina_wing'); ge(m.species,'foraging space',m.space,'GV10_OSPINA_TABLE1'); ge(m.species,'foraging mode',m['mode'],'GV10_OSPINA_TABLE1')
m=X('substrates'); ge(pd.concat([m.a,m.b]),'foraging substrate',pd.concat([m.a_strate,m.b_strate]),'foraging_substrates.csv'); used('extra:substrates','foraging'); m=X('region_bands'); ge(m.species,'call band class, '+m.region,m.band,'region_species_bands.csv'); used('extra:region_bands','foraging')
m=X('mangrove'); 
for c_ in('over4m','above_to4m','beside_open','beside_surface','inside'): ge(m.species,'mangrove passes: '+c_,m[c_],'mangrove.csv')
m=X('pafuri')
for c_ in('open_pct','water_pct','pasture_pct','around_trees_pct','woodland_pct','foliage_surface_pct','within_canopy_pct'): ge(m.species,'tracked time: '+c_,m[c_],'pafuri.csv')
m=X('tracking'); ge(m.species,'main stratum by tracking',m.stratum,'tracking.csv')
for x in('mangrove','pafuri','tracking'): used('extra:'+x,'foraging')
G=pd.concat(G,ignore_index=True); G['accepted_key']=A(G.name_original); G=G.drop_duplicates()
# ---- food links
D_=[]
def fl(**k): D_.append(pd.DataFrame(k))
m=X('b64c_food'); m.columns=[c_.strip() for c_ in m.columns]; fl(name_original=m['animal.accepted.species'],food=m.WCVP_plant_species_name,food_kind='plant',locality=m.locality,country=m.country,lat=num(m.latitude),lon=num(m.longitude),study=m['study.id'],source='seed-dispersal networks (B64C)'); used('extra:b64c_food','food_links')
m=X('documented_food_links'); fl(name_original=m.species,food=m.food,food_kind='plant',study=m.net,source='documented_food_links.csv'); used('extra:documented_food_links','food_links','may repeat studies in the B64C networks')
m=pd.read_csv(CO/'../verify_voice_bone_v1/inputs/neobat_tree_shrub_ledger.csv',dtype=str); fl(name_original=m.sp,food=m.plant,food_kind='plant',growth_form=m.form,study=m.ref,source='NeoBat interactions')
m=Q('exp_diet_native_recovered'); fl(name_original=m.bat_original,food=m.food_original,food_kind='plant',count=num(m['count']),denominator=num(m.denominator),study=m.campaign,source=m.source); used('exp_diet_native_recovered','food_links')
m=Q('exp_historical_diet_unique_links'); fl(name_original=m.bat_key,food=m.food_label,food_kind='plant',study=m.study_label,source='exp_historical_diet_unique_links'); used('exp_historical_diet_unique_links','food_links','may repeat other link lists')
m=Q('int_supi_layer_interactions_v15'); m=m[m.interaction_frequency>0]; fl(name_original=m.bat_original,food=m.plant_original,food_kind='plant',layer=m.layer,count=m.interaction_frequency,locality=m.site,country='Brazil',study='Supi et al. 2026',source='doi:'+m.source_doi); used('int_supi_layer_interactions_v15','food_links','zero cells left out')
for tb,k in(('plants','plant'),('insects','insect'),('arachnids','arachnid')):
    m=Q(f'int_bulk_afrobat_detailed_diet_{tb}_v10')
    for c_ in m.columns[9:]:
        if c_=='name_key': continue
        v=num(m[c_]); s=m[v>0]
        if len(s): fl(name_original=s.SpeciesEpithet,food=c_.replace('.fam','').replace('.ord',''),food_kind=k,count=v[v>0].values,study='AfroBaT (2 typical, 1 occasional)',source='doi:10.6084/m9.figshare.23587260')
    used(f'int_bulk_afrobat_detailed_diet_{tb}_v10','food_links')
m=X('itaya_food'); cd=X('itaya_codes').set_index('bat_code').species; s=m.assign(b=m.bat_codes.astype(str).str.split(r'[,; ]+')).explode('b'); s=s[s.b.isin(cd.index.astype(str))]; cd.index=cd.index.astype(str); fl(name_original=s.b.map(cd),food=s.plant_as_reported,food_kind='plant',locality='Itaya, Peru',country='Peru',study='Itaya appendix 4',source='itaya_food_appendix4.csv'); used('extra:itaya_food','food_links'); used('extra:itaya_codes','food_links')
m=X('diet_constituents'); fl(name_original=m.species,food=m.item,food_kind='food item',count=num(m.samples_containing),locality=m.site,study='diet_constituents.csv',source='diet_constituents.csv'); used('extra:diet_constituents','food_links')
m=X('regional_links'); fl(name_original=m.bat,food=m.accepted_name,food_kind='plant',locality=m.area_name,study='regional_link_channels.csv',source='NeoBat interactions, by botanical area'); used('extra:regional_links','food_links','same source records as the NeoBat ledger, summarised by area')
D_=pd.concat(D_,ignore_index=True); D_['accepted_key']=A(D_.name_original); D_=D_.dropna(subset=['food']).drop_duplicates()
# ---- resources and forest structure
R_=[]
def rs(**k): R_.append(pd.DataFrame(k))
m=Q('exp_cistrone_insect_native'); rs(kind='insects in traps',site=m.forest,plot=m['plot'],layer=m.layer,taxon=m.taxon_original,value=num(m['count']),unit='individuals',source=m.source_url); used('exp_cistrone_insect_native','resources')
m=X('basset_insects').melt(id_vars='Order',value_vars=['Litter','Understory','Canopy','UpperCanopy'],var_name='layer'); rs(kind='arthropods by layer',site='Panama canopy project',layer=m.layer,taxon=m.Order,value=num(m.value),unit='individuals',source='Basset et al., order margins'); used('extra:basset_insects','resources')
m=X('borneo_crop'); rs(kind='height of the fig crop',site='Borneo',taxon=m.plant,value=m.midpoint_crop_m,value_lo=m.min_crop_m,value_hi=m.max_crop_m,unit='m',source='Shanahan 2000'); used('extra:borneo_crop','resources')
m=X('png_height'); rs(kind='share of ripe fruit above a height, '+m.arm.astype(str)+', '+m.weight.astype(str),site='Papua New Guinea',taxon=m.group,layer='>='+m.threshold_m.astype(str)+' m',value_lo=m.resource_lower,value_hi=m.resource_upper,unit='share',source='Hazell et al. 2025, doi:10.1002/ece3.72511'); used('extra:png_height','resources')
m=X('amana_supply'); rs(kind='fruiting plants',site='Amana '+m.habitat,plot=m.transect.astype(str),layer=m.layer,taxon=m.genus,value=num(m.mean_fruiting_plants),unit='mean plants',source='Marques, Ramos Pereira and Palmeirim'); used('extra:amana_supply','resources')
m=X('flower_month'); rs(kind='flowering, '+m.group.astype(str),site='flower_availability_transfer',date='month '+m.month.astype(str),taxon=m.plant_code,value=num(m.abundance),unit='abundance index',source='flower_availability_transfer/month_availability.csv'); used('extra:flower_month','resources')
m=X('calakmul')
for c_,k,uu in(('mass_kg_ha','fruit mass','kg/ha'),('fruit_density_ha','fruit density','per ha'),('captures','fruit bats captured','individuals')): rs(kind=k,site='Calakmul '+m.locality.astype(str),plot=m.habitat,date=m.season,value=num(m[c_]),unit=uu,source='calakmul_resource_mass/table4.csv')
used('extra:calakmul','resources'); m=X('norway_hours')
for c_,k,uu in(('insects_per_valid_image','insects per camera image','per image'),('accepted_clip_count','bat clips','clips')): rs(kind=k,site='Norway '+m.site.astype(str),date=m.hour,value=num(m[c_]),unit=uu,source='ext11_source_admission/norway')
used('extra:norway_hours','resources'); used('extra:norway_towers','legacy/old_tables','nightly totals of the hourly rows')
m=Q('exp_resource_position_experiment'); rs(kind='prey capture success by position',site='experiment',layer=m.position,plot=m.distance_cm.astype(str)+' cm from the surface',value=m.fraction,unit='share of trials',source='doi:'+m.source_doi); used('exp_resource_position_experiment','resources')
a=Q('int_cevennes_site_features_v26'); z_=a[a.feature_scope=='moth']; w_=pd.DataFrame([json.loads(x) for x in z_.feature_json]).drop(columns=['SiteID','PairID'],errors='ignore'); w_['site']=('Cevennes '+z_.site_key).values; w_=w_.melt(id_vars='site',var_name='taxon'); rs(kind='moths',site=w_.site,taxon='moths, '+w_.taxon.str.lower(),value=num(w_.value),unit='individuals',source='doi:10.1038/s41598-021-89660-z')
R_=pd.concat(R_,ignore_index=True).dropna(subset=['value','value_lo','value_hi'],how='all')
E=[]
def st(**k): E.append(pd.DataFrame(k))
m=Q('exp_gedi_native_layers'); st(site=m.forest,layer_lo_m=m.layer_index*5,layer_hi_m=m.layer_index*5+5,variable='plant area volume density',value=m.pavd_source_native,unit='m2 m-3',support=m.support,source='GEDI'); used('exp_gedi_native_layers','forest_structure')
m=X('gedi_profile'); 
for c_ in m.columns[2:]:
    v=num(m[c_])
    if v.notna().any(): st(site=m.f,variable='gedi '+c_,value=v,unit='',support=m.scenario,source='two_trait_sdm environment.csv')
used('extra:gedi_profile','forest_structure'); m=X('gedi_env')
for c_ in('shots','days','canopy','gap','density','pgap'): st(site=m.forest,variable='gedi '+c_,value=num(m[c_]),unit='',support=m.aggregation,source='heldforest_structure_mixture/environment.csv')
used('extra:gedi_env','forest_structure'); m=X('gedi_shots'); s=m.groupby('f').d30.agg(['size','mean','std']).reset_index(); st(site=s.f,variable='gedi 30-35 m density, mean of '+s['size'].astype(str)+' shots',value=s['mean'],unit='m2 m-3',support='footprints',source='two_trait_sdm shots.csv.gz'); used('extra:gedi_shots','forest_structure','18,453 footprints summarised by forest')
m=Q('forest_environment_sources')
for c_ in m.columns:
    if c_.endswith('_source_native'):
        v=num(m[c_]); 
        if v.notna().any(): st(site=m.landscape_id,variable=c_.replace('_source_native',''),value=v,unit='source unit',support=m.support,source=m.source)
used('forest_environment_sources','forest_structure'); m=X('height_envelopes')
for c_ in('lower_min','lower_max','upper_min','upper_max'): st(site=m.forest,variable='net height '+c_,value=num(m[c_]),unit='m',support=m.quality,source=m.source)
used('extra:height_envelopes','forest_structure'); m=Q('exp_cistrone_stratum')
for c_ in('open_percent','trap_height_m','moth','diptera','all_insect'):
    if c_ in m: st(site='Apennines '+m['plot'].astype(str)+' '+m.layer.astype(str),variable=c_,value=num(m[c_]),unit='',support='plot and layer',source='doi:10.1016/j.foreco.2026.124382')
used('exp_cistrone_stratum','forest_structure'); m=Q('exp_cistrone_stand')
for c_ in m.columns:
    if c_.startswith('stand_'): st(site='Apennines '+m['plot'].astype(str),variable=c_,value=num(m[c_]),unit='',support='plot',source='doi:10.1016/j.foreco.2026.124382')
used('exp_cistrone_stand','forest_structure'); m=Q('int_kilimanjaro_plot_v16')
for c_ in('elev','mat','map','vegHet','cClosure','cHeight','allFruits','flowers','insects','lui'): st(site='Kilimanjaro '+m['plot'],variable=c_,value=num(m[c_]),unit='source unit',support=m.habitat_description,source='doi:10.6084/m9.figshare.14958312')
used('int_kilimanjaro_plot_v16','forest_structure'); a=Q('int_yoh_site_covariates_v20'); a=a[a.covariate_conflict==0]
for c_,u_ in(('forest_extent',''),('canopy_height_m','m'),('canopy_shape',''),('ruggedness','')): st(site='SAFE '+a.location,variable=c_.replace('_m',''),value=num(a[c_]),unit=u_,support='site',source='Yoh et al. 2023, doi:10.5281/zenodo.7740421')
used('int_yoh_site_covariates_v20','forest_structure','two sites with conflicting values left out'); a=Q('int_cevennes_site_features_v26')
for sc_ in('local','landscape'):
    z_=a[a.feature_scope==sc_]; w_=pd.DataFrame([json.loads(x) for x in z_.feature_json]).drop(columns=['SiteID','PairID'],errors='ignore'); w_['site']=('Cevennes '+z_.site_key).values; w_=w_.melt(id_vars='site'); st(site=w_.site,variable=w_.variable,value=num(w_.value),unit='',support=sc_,source='doi:10.1038/s41598-021-89660-z')
used('int_cevennes_site_features_v26','forest_structure, resources'); E=pd.concat(E,ignore_index=True).dropna(subset=['value'])
# ---- communities without layers
C=[]
def cm_(**k): C.append(pd.DataFrame(k))
a=Q('int_bulk_atlantic_capture_v10'); s=Q('int_bulk_atlantic_site_v10').set_index('ID'); cm_(dataset='ATLANTIC BATS',site=a.ID,date=a.Year_start,name_original=a.Species,value=num(a.Capture_number),unit='captures',method=a.Method,lat=num(a.ID.map(s.Latitude)),lon=num(a.ID.map(s.Longitude)),country=a.ID.map(s.Country),source='Muylaert et al. 2017, doi:10.1002/ecy.2007'); used('int_bulk_atlantic_capture_v10','community'); used('int_bulk_atlantic_site_v10','community, sites')
a=Q('int_bulk_biotime_observations_v11'); cm_(dataset='BioTIME study '+a.study_id.astype(str),site=a.SAMPLE_DESC,date=a.YEAR.astype(str)+'-'+a.MONTH.astype(str)+'-'+a.DAY.astype(str),name_original=a.valid_name,value=num(a.ABUNDANCE),unit='source abundance',lat=a.LATITUDE,lon=a.LONGITUDE,source='BioTIME 2.0, doi:10.1111/geb.70003'); used('int_bulk_biotime_observations_v11','community')
a=Q('int_kilimanjaro_community_v16'); cm_(dataset='Kilimanjaro acoustic',site=a['plot'],name_original=a.Taxonomic_unit,value=num(a.source_activity_count),unit='activity',method='acoustic',country='Tanzania',source='doi:'+a.source_doi); used('int_kilimanjaro_community_v16','community')
a=Q('int_limousin_site_species_v25'); cm_(dataset='Limousin forests',site=a.site_id,name_original=a.taxon,value=num(a.weighted_contacts_hour),unit='weighted contacts per hour',method='acoustic',country='France',source='Barataud and Giosa 2020'); used('int_limousin_site_species_v25','community'); used('int_limousin_site_v25','sites')
a=X('clarke2005').melt(id_vars='species',var_name='site'); cm_(dataset='Trinidad logged forests',site=a.site,name_original=a.species,value=num(a.value),unit='captures',method='capture',country='Trinidad and Tobago',source='Clarke et al. 2005'); used('extra:clarke2005','community')
a=Q('int_dja_habitat_counts_v8'); cm_(dataset='Dja, Cameroon',site=a.habitat,name_original=a.source_taxon,value=num(a['count']),unit='captures',method='capture',country='Cameroon',source=a.source_url); used('int_dja_habitat_counts_v8','community')
a=X('iwokrama_appendix'); cm_(dataset='Iwokrama, all nets',site='Iwokrama',name_original=a.species,value=num(a.all_survey_count),unit='captures',method='capture',country='Guyana',source='Lim and Engstrom 2001, appendix'); used('extra:iwokrama_appendix','community')
a=X('madagascar_counts').melt(id_vars='species',var_name='date'); cm_(dataset='Madagascar season samples',site='Madagascar',date=a.date,name_original=a.species,value=num(a.value),unit='samples',country='Madagascar',source='fd13/verified_madagascar_season_counts.csv'); used('extra:madagascar_counts','community')
for (tb,) in d.execute("select name from sqlite_master where type='table' and name like 'int_cameroon%'").fetchall():
    a=Q(tb); cc=[c_ for c_ in a.columns if re.search('count|capture',c_)]; tt=[c_ for c_ in a.columns if 'tax' in c_ or 'species' in c_]
    if cc and tt: cm_(dataset='Mbam Minkom, Cameroon',site='Mbam Minkom',name_original=a[tt[0]],value=num(a[cc[0]]),unit='captures',method='mixed nets',country='Cameroon',source='Grunwald et al. 2024, doi:10.3161/15081109ACC2024.26.2.011 ('+tb+')'); used(tb,'community')
a=Q('int_mbam_table2_v20'); cm_(dataset='Mbam Minkom, Cameroon',site='Mbam Minkom',name_original=a.taxon_original,value=num(a.captures),unit='captures',method='mixed nets',country='Cameroon',source='Grunwald et al. 2024, doi:'+a.doi); used('int_mbam_table2_v20','community, trait_values')
a=Q('macro_nigeria2019_site_corrected').melt(id_vars='taxon_original',value_vars=['A1','A2','B1','B2','C1','C2'],var_name='site'); cm_(dataset='Southern Nigeria, nets at mixed heights',site=a.site,name_original=a.taxon_original,value=num(a.value),unit='captures',method='capture',country='Nigeria',source='doi:10.11609/jott.5294.11.14.14788-14801'); used('macro_nigeria2019_site_corrected','community')
a=Q('exp_experiment_native_additions'); cm_(dataset='El Ocote fruit addition',site=a.arm.astype(str)+', bait at '+a.bait_height_m.astype(str)+' m',name_original=a.bat_original,value=num(a['count']),unit='captures',method='capture, experiment',country='Mexico',source=a.source_url); used('exp_experiment_native_additions','community','experiment arms')
a=Q('macro_palanan2017_audit').melt(id_vars='taxon_original',value_vars=['ridge','stream','edge'],var_name='site'); cm_(dataset='Palanan, by landform',site=a.site,name_original=a.taxon_original,value=num(a.value),unit='captures',method='capture',country='Philippines',source='doi:10.3161/15081109ACC2017.19.2.007'); used('macro_palanan2017_audit','community, trait_values, layer_records')
# --- v27: Borneo, Cansiglio, Cevennes, Philippines
ph=Q('int_yoh_phonic_taxon_v20'); PH={c_:str(t_).replace('\xa0',' ') for c_,t_ in zip(ph.phonic_code,ph.taxon_original)}; PHK={c_:acc(t_)[0] for c_,t_,l_ in zip(ph.phonic_code,ph.taxon_original,ph.identification_level) if l_=='Species'}
it=set(Q('int_mdd_country_species_pool_v11').query("country=='Italy'").mdd_key); cz=Q('int_cansiglio_acoustic_event_v20'); CK={}
for c_ in cz.SPECIES.dropna().unique():
    z_=[k_ for k_ in it if len(c_)==6 and k_.split('_')[0][:3]==c_[:3].lower() and k_.split('_')[1][:3]==c_[3:].lower()]; CK[c_]=z_[0] if len(z_)==1 else None
CK.update(EPTSER=acc('eptesicus_serotinus')[0],EPTNIL=acc('eptesicus_nilssonii')[0]); print('Cansiglio codes without a species',[a_ for a_,b_ in CK.items() if b_ is None])
a=Q('int_yoh_site_date_phonic_v20'); cm_(dataset='SAFE Borneo, acoustic',site='SAFE '+a.location,date=a.date,name_original=a.phonic_code.map(PH).fillna(a.phonic_code),value=num(a.archived_events),unit='classified recordings',method='acoustic, '+a.habitat.fillna('habitat not given'),country='Malaysia',source='Yoh et al. 2023, doi:10.5281/zenodo.7740421',code=a.phonic_code); used('int_yoh_site_date_phonic_v20','community')
a=Q('int_yoh_publication_table1_v20'); cm_(dataset='SAFE Borneo, published totals',site=a.habitat_pub,name_original=a.phonic_code.map(PH).fillna(a.phonic_code),value=num(a.published_passes),unit='passes; '+a.detector_nights.astype(str)+' detector nights, '+a.detector_sites.astype(str)+' sites',method='acoustic',country='Malaysia',source='Yoh et al. 2023, doi:10.1111/1365-2664.14398, Table 1',code=a.phonic_code); used('int_yoh_publication_table1_v20','community')
a=Q('int_cansiglio_site_date_phonic_v20'); cm_(dataset='Cansiglio, acoustic',site='Cansiglio '+a.SITE.astype(str),date=a.DATE,name_original=a.SPECIES,value=num(a.archived_events),unit='classified recordings',method='acoustic, treatment '+a.TREATMENT.astype(str),country='Italy',source='doi:10.5281/zenodo.21808015',code=a.SPECIES); used('int_cansiglio_site_date_phonic_v20','community')
a=Q('int_cevennes_bat_activity_v26'); cm_(dataset='Cevennes mixed and pure stands',site='Cevennes '+a.site_key,date='night '+a.night.astype(str),name_original=a.taxon_label,value=num(a.activity_minutes),unit='minutes with activity',method='acoustic, error risk up to '+a.maximum_error_risk_pct.astype(str)+' %',country='France',source='doi:10.1038/s41598-021-89660-z'); used('int_cevennes_bat_activity_v26','community','two error thresholds for the same nights; use one')
a=pd.DataFrame([json.loads(x) for x in Q('int_philippines_source_native_v23').source_record_json]); cm_(dataset='Fruit bats of Philippine protected areas',site=a.island+' '+a.decimalLatitude.astype(str)+' '+a.decimalLongitude.astype(str),date=a.eventDate,name_original=a.scientificName,value=num(a.individualCount),unit='captures',method=a.samplingProtocol,lat=num(a.decimalLatitude),lon=num(a.decimalLongitude),country='Philippines',source='GBIF Asia, fruitbatsofedc'); used('int_philippines_source_native_v23','community','the same records are in occurrences without counts by habitat')
C=pd.concat(C,ignore_index=True).dropna(subset=['value']); C['accepted_key']=A(C.name_original); m_=C.code.notna() if 'code' in C else False; C.loc[m_,'accepted_key']=C.code[m_].map({**PHK,**CK}); C=C.drop(columns='code')
# --- single recordings
a=Q('int_yoh_acoustic_event_v20'); b=cz; e1=pd.DataFrame(dict(dataset='SAFE Borneo',site='SAFE '+a.location,condition=a.habitat,date=a.date,time=a.time,name_original=a.phonic_code,accepted_key=a.phonic_code.map(PHK),confidence=num(a.confidence),met_threshold=a.threshold,checked_by_hand=a.manual_id.replace('NA',None),source='doi:10.5281/zenodo.7740421'))
e2=pd.DataFrame(dict(dataset='Cansiglio',site='Cansiglio '+b.SITE.astype(str),condition=b.TREATMENT,date=b.DATE,time=b['TIME-12'],name_original=b.SPECIES,accepted_key=b.SPECIES.map(CK),pulses=num(b.PULSES),duration_ms=num(b.Dur),freq_max_khz=num(b.Fmax),freq_min_khz=num(b.Fmin),freq_mean_khz=num(b.Fmean),freq_knee_khz=num(b.Fk),slope_sc=num(b.Sc),possible_repeat=b.duplicate_candidate,source='doi:10.5281/zenodo.21808015')); EV=pd.concat([e1,e2],ignore_index=True)
used('int_yoh_acoustic_event_v20','acoustic_events'); used('int_cansiglio_acoustic_event_v20','acoustic_events'); used('int_yoh_phonic_taxon_v20','species, species_names','codes read into species'); used('int_community_raw_rows_v19','not copied','raw rows of the two recording archives; the same recordings are in acoustic_events, the originals are at doi:10.5281/zenodo.7740421 and 21808015')
# ---- occurrences
a=Q('int_bulk_africa_occurrence_v10'); b=Q('int_bulk_seasia_occurrence_v10'); e=Q('int_bulk_batmapph_occurrence_v11'); K=[pd.DataFrame(dict(dataset='African bat database',record='row '+a.source_row.astype(str),name_original=a.source_taxon,lat=num(a.Latitude),lon=num(a.Longitude),country=a.Country,date=a.Date,year=num(a.Year),basis='voucher',licence='see source',source='Monadjem et al. 2024, doi:10.1038/s41597-024-04170-7'))]
for z_,nm_,li in((b,'SEABCRU publisher, GBIF',None),(e,'BatMapPH, GBIF','CC0')): K.append(pd.DataFrame(dict(dataset=nm_,record='gbif:'+z_.key.astype(str),name_original=z_.species.fillna(z_.scientificName),lat=num(z_.decimalLatitude),lon=num(z_.decimalLongitude),uncertainty_m=num(z_.coordinateUncertaintyInMeters),country=z_.countryCode,date=z_.eventDate,year=num(z_.year),basis=z_.basisOfRecord if 'basisOfRecord' in z_ else None,licence=z_.license if li is None and 'license' in z_ else li,source='gbif dataset '+z_.datasetKey)))
for x in('int_bulk_africa_occurrence_v10','int_bulk_seasia_occurrence_v10','int_bulk_batmapph_occurrence_v11'): used(x,'occurrences')
a=Q('int_bulk_gbif_regional_occurrence_v12'); have=set(K[1].record)|set(K[2].record); r_='gbif:'+a.gbifID.astype(str); print('GBIF regional rows',len(a),'already present',r_.isin(have).sum()); a=a[~r_.isin(have)]
K.append(pd.DataFrame(dict(dataset='GBIF, 16 countries of Africa and Asia',record='gbif:'+a.gbifID.astype(str),name_original=a.species.fillna(a.scientificName),lat=num(a.decimalLatitude),lon=num(a.decimalLongitude),uncertainty_m=num(a.coordinateUncertaintyInMeters),country=a.countryCode,date=a.eventDate,year=num(a.year),basis=a.basisOfRecord,licence=a.license,individuals=num(a.individualCount),maybe_in_african_database=a.africa_possible_duplicate,source='gbif dataset '+a.datasetKey.astype(str)))); used('int_bulk_gbif_regional_occurrence_v12','occurrences','records already held from SEABCRU and BatMapPH not repeated'); used('v12/sample_snapshot','occurrences','replaced by the full snapshot')
K=pd.concat(K,ignore_index=True); K['accepted_key']=A(K.name_original)
chk=Q('int_guadeloupe_detection_v23'); assert len(chk)==len(lay[lay.landscape_id=='Guadeloupe']) and int(chk.detected.sum())==int(lay[lay.landscape_id=='Guadeloupe'].presence.sum()); used('int_guadeloupe_detection_v23','layer_records')
LC=Q('int_meta_bat_plots_v22'); ms=Q('int_meta_bat_sites_v22'); LC.columns=[c_.lower() for c_ in LC.columns]; used('int_meta_bat_plots_v22','layer_community')
cl=Q('int_mdd_country_species_pool_v11')[['mdd_key','country']].rename(columns=dict(mdd_key='accepted_key')); used('int_mdd_country_species_pool_v11','country_list')
si=X('sisters'); si=si[['a','b','family','sister_trees','age_ma','age05_ma','age95_ma','shared','jaccard']].rename(columns=dict(shared='shared_cells')); si['a_accepted']=A(si.a); si['b_accepted']=A(si.b); used('extra:sisters','sister_species')
KS=pd.DataFrame(); KEPT=[]
if len(sys.argv)>6: KD=pathlib.Path(sys.argv[6]); exec(compile((pathlib.Path(__file__).parent/'kept.py').read_text(),'kept.py','exec'))
pickle_=dict(lay=lay,fs=fs,h=h,p=p,H=H,T=T,G=G,D=D_,R=R_,E=E,C=C,K=K,cl=cl,si=si,LC=LC,EV=EV,KS=KS,KEPT=pd.DataFrame(KEPT,columns=['file','table'])); import pickle; pickle.dump((pickle_,RES,MAP),open(OUT/'stage1.pkl','wb'))
for k,v in pickle_.items(): print(f'{k:4s} rows {len(v):7d}  species {v.accepted_key.nunique() if "accepted_key" in v else 0:5d}  unresolved names {v[v.accepted_key.isna()].name_original.nunique() if "accepted_key" in v and "name_original" in v else 0}')
