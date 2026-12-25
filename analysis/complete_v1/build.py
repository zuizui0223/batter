"""python3 build.py : one name per species, every value held in the repository, with its source and level."""
import numpy as np,pandas as pd
D=pd.read_csv('../meta_v1/inputs/surveys.csv'); W=pd.read_csv('inputs/int_trait_wide_v4.csv',low_memory=False).set_index('concept_key'); G=pd.read_csv('inputs/guild_concept_v7.csv').set_index('concept_key'); F=pd.read_csv('../all_families_v1/results/finger_values.csv').set_index('taxon_key')
SAFE=dict(artibeus_cinereus='dermanura_cinerea',artibeus_gnomus='dermanura_gnoma',gardnerycteris_crenulata='mimon_crenulatum',lophostoma_silvicola='lophostoma_silvicolum',tonatia_silvicola='lophostoma_silvicolum',pteronotus_parnelli='pteronotus_parnellii',vampyressa_bidens='vampyriscus_bidens',molossus_ater='molossus_rufus',lissonycteris_angolensis='myonycteris_angolensis',tonatia_carrikeri='lophostoma_carrikeri')
RANGE={('BCI','tonatia_bidens'):'tonatia_saurophila',('Pakitza','tonatia_bidens'):'tonatia_saurophila',('BCI','vampyressa_pusilla'):'vampyressa_thyone'}
alt={'dermanura_gnoma':['artibeus_gnomus'],'dermanura_cinerea':['artibeus_cinereus'],'dermanura_glauca':['artibeus_glaucus'],'dermanura_anderseni':['artibeus_anderseni'],'mimon_crenulatum':['gardnerycteris_crenulata','gardnerycteris_crenulatum'],'lophostoma_silvicolum':['lophostoma_silvicola'],'eptesicus_nilssonii':['cnephaeus_nilssonii'],'eptesicus_serotinus':['cnephaeus_serotinus'],'eptesicus_brasiliensis':['neoeptesicus_brasiliensis'],'eptesicus_furinalis':['neoeptesicus_furinalis'],'eptesicus_chiriquinus':['neoeptesicus_chiriquinus'],'lonchophylla_thomasi':['hsunycteris_thomasi'],'myonycteris_angolensis':['lissonycteris_angolensis'],'molossus_rufus':['molossus_ater'],'uroderma_convexum':['uroderma_bilobatum_convexum'],'lophostoma_carrikeri':['tonatia_carrikeri'],'vampyriscus_bidens':['vampyressa_bidens']}
def rename(d,rng):
    d=d.copy(); d['name_in_source']=d.taxon_key; d['taxon_key']=d.taxon_key.replace(SAFE)
    if rng:
        for (f,a),b in RANGE.items(): d.loc[(d.landscape_id==f)&(d.taxon_key==a),'taxon_key']=b
    assert not d.duplicated(['landscape_id','panel_id','method','taxon_key']).any(),d[d.duplicated(['landscape_id','panel_id','method','taxon_key'],keep=False)]
    return d
A=rename(D,True); SP=sorted(set(A.taxon_key)|set(rename(D,False).taxon_key)); u=A.copy(); u['taxon_key']=u.taxon_key; first=lambda c:pd.concat([D.assign(taxon_key=D.taxon_key.replace(SAFE)),D]).dropna(subset=[c]).groupby('taxon_key')[c].first()
T=pd.DataFrame(index=SP); names=lambda k:[k]+alt.get(k,[])
def fill(col,wide,log=True,sgn=1,skip=()):
    o=first(col); v,s=[],[]
    for k in SP:
        if k in o.index and k not in skip: v.append(o[k]); s.append('used before'); continue
        h=[(W.loc[n,wide],W.loc[n,wide+'__source']) for n in names(k) if n in W.index and np.isfinite(W.loc[n,wide]) and k not in skip]; h=[x for x in h if 'imput' not in str(x[1])]
        v.append((sgn*np.log(h[0][0]) if log else h[0][0]) if h else np.nan); s.append(h[0][1] if h else None)
    T[col]=v; T[col+'_source']=s
BAD=('dermanura_anderseni','vampyriscus_brocki'); fill('mass','mass_g',skip=BAD); fill('ar','aspect_ratio'); fill('wl','wing_loading_N_m2',skip=BAD); fill('fa','forearm_mm'); fill('voice','call_bandwidth_khz',sgn=-1); fill('peak','peak_frequency_khz',sgn=-1) if 'peak' in D else None
pk=[next((W.loc[n,'peak_frequency_khz'] for n in names(k) if n in W.index and np.isfinite(W.loc[n,'peak_frequency_khz'])),np.nan) for k in SP]; T['peak']=-np.log(pk)
for k,v,s in(('lasiurus_cinereus',26.0-19.7,'regional_calls'),('nycticeius_humeralis',63.0-36.1,'regional_calls'),('pteronotus_gymnonotus',13.03,'sisters'),('mimon_crenulatum',20.22,'species_traits'),('dermanura_phaeotis',47.6,'int_trait_wide')):
    if k in T.index and np.isnan(T.voice[k]): T.loc[k,'voice']=-np.log(v); T.loc[k,'voice_source']=s
extra=dict(diaemus_youngi=36.3,carollia_benkeithi=11.5)
for k,v in extra.items(): T.loc[k,'mass']=np.log(v); T.loc[k,'mass_source']='regional tables'
T.loc['diaemus_youngi',['ar','fa']]=[np.log(8.5),np.nan]; T.loc['carollia_benkeithi','ar']=np.log(6.31)
T['bone']=[next((F.log_ratio[n] for n in names(k) if n in F.index),np.nan) for k in SP]; T['bone_level']=[next((F.level[n] for n in names(k) if n in F.index),np.nan) for k in SP]
g0=first('guild'); fam=first('family'); gf={k.split('_')[0]:v for k,v in fam.items()}
T['family']=[fam.get(k) or gf.get(k.split('_')[0]) for k in SP]; T.loc[T.index.str.startswith('diaemus'),'family']='Phyllostomidae'
# values found only outside the csv tables: Roemer 2019 table IV (json), Husson 1962 vouchers (json), Rubio 2014 annex 1 (json; third phalanx of digit III not reported)
import json
roe=[dict(q,species=q['species'].replace('myotis_daubentoni','myotis_daubentonii') if q['species'].endswith('daubentoni') else q['species']) for q in json.load(open('inputs/VP8_INPUT.json'))['roemer']]
for q in roe:
    k=q['species']
    if k in T.index and np.isnan(T.bone[k]) and q['D3'] and q['D5']: T.loc[k,['bone','bone_level']]=[np.log(q['D3']/q['D5']),2]; print('finger, Roemer 2019:',k)
    if k in T.index and np.isnan(T.voice[k]) and q['BW']: T.loc[k,'voice']=-np.log(q['BW']); T.loc[k,'voice_source']='Roemer 2019'; print('bandwidth, Roemer 2019:',k)
for k,a,b in(('chiroderma_villosum',108.75,71),('choeroniscus_minor',74.3,48.5),('phylloderma_stenops',146,102.5)):
    if np.isnan(T.bone[k]): T.loc[k,['bone','bone_level']]=[np.log(a/b),3]; print('finger, Husson 1962:',k)
ru=pd.read_csv('inputs/rubio2014_annex1.csv').set_index('species'); ru['lp']=np.log(ru.D3partial/ru.D5); sh=[k for k in ru.index if k in T.index and T.bone_level.get(k,9)<=3]; off=(T.bone[sh]-ru.lp[sh]); print('Rubio, shared species',len(sh),'offset',off.mean().round(3),'sd',off.std().round(3),'r',np.corrcoef(T.bone[sh],ru.lp[sh])[0,1].round(2))
for k in ru.index:
    if k in T.index and np.isnan(T.bone[k]) and np.isfinite(ru.lp[k]) and T.family[k]=='Phyllostomidae': T.loc[k,['bone','bone_level']]=[ru.lp[k]+off.mean(),4]; print('finger, Rubio 2014 with correction:',k,int(ru.n[k]))
if np.isnan(T.bone['corynorhinus_townsendii']): T.loc['corynorhinus_townsendii',['bone','bone_level']]=[np.log(63.5573/50.6487),4]
if 'rhinolophus_landeri' in T.index: T.loc['rhinolophus_landeri',['bone','bone_level']]=[np.log(1.24390244),3]
T['invertebrate_diet']=[next((x for x in [first('invertebrate_diet').get(k,np.nan)]+[W.loc[n,'diet_invertebrate_pct'] for n in names(k) if n in W.index] if np.isfinite(x)),np.nan) for k in SP]
T['guild']=None; T['guild_source']=None
for k in SP:
    g=g0.get(k); s='used before'
    if g in(None,'unknown') or pd.isna(g):
        g,s=next(((G.guild_v7[n],'guild_v7 '+str(G.status_v7[n])) for n in names(k) if n in G.index and G.guild_v7[n] not in('unknown',np.nan)),(None,None))
        if g is None: g,s=next((('fruit','diet table') for n in names(k) if n in G.index and G.trophic_guild[n]=='fruit' and T.family[k]=='Pteropodidae'),(None,None))
    T.loc[k,['guild','guild_source']]=[g,s]
T.loc['diaemus_youngi',['guild','guild_source']]=['blood','genus-level, vampire']; T.loc['tonatia_saurophila','guild']=T.guild['tonatia_saurophila']
hd=D.assign(taxon_key=D.taxon_key.replace(SAFE)).groupby('taxon_key').high_duty.max(); T['high_duty']=[bool(hd.get(k,False)) or T.family[k] in('Rhinolophidae','Hipposideridae') for k in SP]
T.index.name='taxon_key'; T.to_csv('inputs/traits.csv')
for nm,r in(('surveys.csv',True),('surveys_ranges_not_merged.csv',False)):
    d=rename(D,r)[['landscape_id','panel_id','method','taxon_key','name_in_source','n','q','origin']]
    for c in('bone','bone_level','voice','peak','family','invertebrate_diet','high_duty','mass','wl','ar','fa','guild'): d[c]=d.taxon_key.map(T[c])
    d.to_csv('inputs/'+nm,index=False)
S=pd.read_csv('inputs/surveys.csv'); u0=D.drop_duplicates('taxon_key'); u1=S.drop_duplicates('taxon_key'); print('names',len(u0),'-> species',len(u1)); R=[]
for c in('bone','voice','mass','ar','wl','fa','invertebrate_diet','guild','family'): R.append(dict(trait=c,species_before=int(u0[c].notna().sum()-(u0[c]=='unknown').sum()),species_now=int(u1[c].notna().sum()),rows_before=int((D[c].notna()&(D[c]!='unknown')).sum()),rows_now=int(S[c].notna().sum()),rows=len(S)))
R=pd.DataFrame(R); R.to_csv('results/coverage.csv',index=False); print(R.to_string())
for c in('bone','voice','guild','mass'): print(c,'still missing:',[f'{k}({n})' for k,n in S[S[c].isna()].groupby('taxon_key').n.sum().round().astype(int).sort_values(ascending=False).head(60).items()])
