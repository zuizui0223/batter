"""PCC11 source-only census of paired layer and habitat records."""
import json,hashlib,io
from pathlib import Path
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
P=HERE.parent/'macro_community_fd/wing_call_transfer/functional_layer_manuscript'
H={'Auto_UC_species_clean.csv':'cd4dd59e8e6ad93ed60bcd2c568f997cd97b7872846f1377bdd47f84749900c7','README.txt':'c1140d1b0f8cdbdf3d6b10d9e82d2f603505a5d6a232aeeb2c493061ae4bdaab'}
# Mapping only unambiguous binomials in README; PG not admitted until spelling corroborated.
CODES={'CB':'cormura_brevirostris','EB':'eptesicus_brasiliensis','FH':'furipterus_horrens','MRN':'myotis_riparius','PK':'peropteryx_kappleri','PM':'peropteryx_macrotis','P5':'pteronotus_alitonus','PP':'pteronotus_personatus','RN':'rhynchonycteris_naso','SB':'saccopteryx_bilineata','SL':'saccopteryx_leptura'}
def blob(path,h):
    b=path.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()==h
    return b
def read():
    for n,h in H.items():
        b=(HERE/'intake'/('yoh_'+n)).read_bytes();assert hashlib.sha256(b).hexdigest()==h
    d=pd.read_csv(HERE/'intake/yoh_Auto_UC_species_clean.csv')
    key=['Season','Location','Transect','Distance','Habitat','Species']
    assert len(d)==2664 and d[key+['No.']].notna().all().all() and not d.duplicated(key).any()
    assert np.isfinite(d['No.']).all() and d['No.'].ge(0).all() and np.allclose(d['No.'],np.round(d['No.']))
    assert set(d.Habitat)=={'C','U'} and d.Transect.nunique()==4 and d.Location.nunique()==2
    assert d.Transect.groupby(d.Transect).size().size==4 and d.groupby('Transect').Location.nunique().eq(1).all()
    assert d.Distance.between(-1000,1000).all() and (d.Distance%50==0).all()
    t=pd.read_csv(io.BytesIO(blob(P/'mass_audit.csv','2641250010f576d5c2663113871d3f83277e10c7')))
    with np.load(io.BytesIO(blob(P/'all_pair_layer_transfer/node_ages.npz','f94a6f2547711512d8191e69861d331936bfc12a')),allow_pickle=False) as z:
        names=z['names'].tolist()
        A=z['ages_ma'].astype(float)
    assert A.shape==(20,len(names),len(names))
    K=(1-A/A.max(axis=(1,2),keepdims=True)).mean(axis=0)
    mass=t.set_index('species').analysis_mass_g.to_dict();tip={s:i for i,s in enumerate(names)}
    mapping={c:dict(species=s,mass=float(mass[s]),tip=tip[s]) for c,s in CODES.items() if s in mass and pd.notna(mass[s]) and mass[s]>0 and s in tip}
    return d,mapping,K
def run():
    d,mapping,K=read()
    coords=['Season','Location','Transect','Distance']
    pair=d.pivot(index=coords+['Species'],columns='Habitat',values='No.').reset_index()
    pair['complete']=pair[['C','U']].notna().all(axis=1)
    complete=pair[pair.complete].copy()
    complete=complete[complete.Distance.ne(0)]
    complete['d']=complete.Distance.abs();complete['side']=np.where(complete.Distance.gt(0),'primary','secondary')
    four=complete.pivot(index=['Season','Location','Transect','d','Species'],columns='side',values=['C','U'])
    four.columns=['_'.join(c) for c in four.columns];four=four.reset_index()
    countcols=['C_primary','U_primary','C_secondary','U_secondary']
    full=four.dropna(subset=countcols).copy()
    eligible=full[full.Species.isin(mapping)]
    counts={}
    for n in [1,5,10]:
        x=eligible[(eligible.C_primary+eligible.U_primary>=n)&(eligible.C_secondary+eligible.U_secondary>=n)]
        counts[str(n)]={'rows':len(x),'taxa':x.Species.nunique(),'transects':x.Transect.nunique(),'sites':x.Location.nunique(),'by_species':x.Species.value_counts().to_dict(),'by_transect':x.Transect.value_counts().to_dict(),'by_season':x.Season.value_counts().to_dict()}
    # Complete physical station pairs for the admitted code roster with explicit rows, not zero-filled.
    station=d.groupby(coords).Habitat.nunique()
    out={'rows':len(d),'codes':sorted(d.Species.unique()),'explicit_zero_rows':int(d['No.'].eq(0).sum()),'count_sum':int(d['No.'].sum()),'station_seasons':len(station),'two_layer_stations':int(station.eq(2).sum()),'station_layer_species_pairs':len(pair),'complete_two_layer_species_pairs':int(pair.complete.sum()),'missing_layer_species_pairs':int((~pair.complete).sum()),'four_cell_rows':len(full),'four_cell_species':full.Species.nunique(),'mapping':mapping,'unmapped':sorted(set(d.Species)-set(mapping)),'per_code':{str(c):{'rows':len(a),'zeros':int(a['No.'].eq(0).sum()),'complete_two':int(pair[pair.Species.eq(c)].complete.sum()),'complete_four':int(full.Species.eq(c).sum())} for c,a in d.groupby('Species')},'threshold_support':counts,'physical_by_season':d.groupby('Season')[['Location','Transect','Distance']].apply(lambda x:len(x.drop_duplicates())).to_dict(),'pair_support_by_transect':full.groupby('Transect').size().to_dict()}
    (HERE/'CENSUS.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('CENSUS',json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':run()
