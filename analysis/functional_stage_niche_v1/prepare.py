"""Source gates and exact paired support. No raw LiDAR redistribution."""
from pathlib import Path
import zipfile,hashlib,json,io,sys
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent;R=P.parents[1];A=P.parents[2]/'artifacts/functional_niche_v1'
if len(sys.argv)>1:A=Path(sys.argv[1])
def sha(b):return hashlib.sha256(b).hexdigest()
def save(d,f):d.to_csv(P/f,index=False)
# Both original Library archives; retain zip identities via hashes; direct raw receipts for Dec28.
zips=[next((A/'library').glob('*/*.zip')),next((A/'library_older').glob('*/*footprints*.zip'))]
rows=[];receipt=[];source=[]
cols=['pavd_z_'+str(i) for i in range(1,7)]
for zz in zips:
    source.append(dict(file=zz.name,sha256=sha(zz.read_bytes()),size=zz.stat().st_size,role='GEDI L2B native footprint archive, original user-owned copy'))
    with zipfile.ZipFile(zz) as z:
        newer='candidates.csv' in z.namelist()
        sites=pd.read_csv(z.open('candidates.csv' if newer else 'sites.csv'))
        receipts=pd.read_csv(z.open('raw_receipts.csv')).set_index('forest') if newer else None
        for s in sites.itertuples():
            b=z.read(('raw/' if newer else '')+s.forest+'.csv.gz')
            d=pd.read_csv(io.BytesIO(b),compression='gzip',dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
            digest=sha(b)
            if newer:assert digest==receipts.loc[s.forest,'sha256'] and len(d)==receipts.loc[s.forest,'raw_unique_shots']
            receipt.append([s.forest,zz.name,len(d),digest,newer])
            p=d[cols];distance=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
            quality=d.l2b_quality_flag_rel3.eq(1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&np.isfinite(p).all(axis=1)&p.ge(0).all(axis=1)&p.sum(axis=1).gt(0)
            for sup,mask in [('5km',quality&distance.le(5)),('2km',quality&distance.le(2)),('highQ',quality&distance.le(5)&d.sensitivity.ge(.95))]:
                h=d[mask];v=h[cols]
                row=dict(forest=s.forest,support=sup,shots=len(h),days=h.time.nunique(),eligible=len(h)>=30 and h.time.nunique()>=2,low=v.iloc[:,:2].mean().mean(),high=v.iloc[:,4:6].mean().mean(),middle=v.iloc[:,2:4].mean().mean(),rh99=h.rh_99.mean(),pgap=h.pgap_theta.mean(),mean_canopy_ge20=h.rh_99.mean()>=20,lat=s.lat,lon=s.lon)
                row.update({f'p{i}':v.iloc[:,i].mean() for i in range(6)})
                rows.append(row)
env=pd.DataFrame(rows);assert len(env)==63 and env[['forest','support']].duplicated().sum()==0
save(env,'gedi_profiles.csv');save(pd.DataFrame(receipt,columns=['forest','archive','raw_shots','sha256','native_receipt_verified']),'gedi_receipts.csv')
# Strict one pair per species/panel. The duplicate Paracou concepts represent competing original labels, exclude entirely.
z=pd.read_csv(R/'database/tables/layer_records.csv.gz',low_memory=False)
z=z[(z.tier=='A')&z.primary_representation.eq(1)&z.n_layers.eq(2)&z['count'].notna()&z.effort.gt(0)&z.accepted_key.notna()&z.layer.isin(['upper','lower'])].copy()
z=z[~z.concept_key.str.contains('sensu',na=False)]
z=z[~((z.landscape_id=='Paracou')&(z.accepted_key=='micronycteris_minuta'))]
k=['method','landscape_id','source_id','panel','station','period','accepted_key']
for x in k:z[x]=z[x].fillna('')
assert not z.duplicated(k+['layer']).any()
z['standard_rate']=z['count']/z.effort
d=z.pivot(index=k,columns='layer',values=['count','standard_rate']).dropna()
d=d.groupby(level=['method','landscape_id','accepted_key']).sum().reset_index()
d.columns=[i if j=='' else i+'_'+j for i,j in d.columns]
d=d[d.count_lower+d.count_upper>=5].copy()
t=pd.read_csv(R/'database/tables/traits.csv.gz');s=pd.read_csv(R/'database/tables/species.csv.gz')[['accepted_key','genus','family']]
assert t.accepted_key.is_unique and s.accepted_key.is_unique
t=t.merge(s,on='accepted_key',validate='one_to_one')
f=['mass_g','peak_frequency_khz','aspect_ratio','wing_loading_N_m2']
d=d.merge(t,on='accepted_key',validate='many_to_one')
d=d[d.diet_invertebrate_pct.ge(50)&d[f].gt(0).all(axis=1)&d.genus.notna()].copy()
d['n']=d.count_lower+d.count_upper;d['y']=d.standard_rate_upper/(d.standard_rate_upper+d.standard_rate_lower)
d=d.rename(columns={'landscape_id':'forest','accepted_key':'bat'})
keep=['method','forest','bat','genus','family','n','count_lower','count_upper','standard_rate_lower','standard_rate_upper','y','diet_invertebrate_pct']+f+['call_bandwidth_khz','call_duration_ms','digit3_over_digit5']
save(d[keep],'macro_cases.csv')
# Local exact species using the same trait cohort; aliases documented in parent
b=pd.read_csv(R/'analysis/measured_resource_heights_v1/paired_bat_passes.csv')
b['bat']=b.key.replace({'eptesicus_serotinus':'cnephaeus_serotinus'})
b=b[b.exact&b.n.gt(0)].merge(t,left_on='bat',right_on='accepted_key',validate='many_to_one')
b=b[b[f].gt(0).all(axis=1)&b.genus.notna()&b.diet_invertebrate_pct.ge(50)].copy()
b['y']=b.canopy/b.n
ord4=['Coleoptera','Diptera','Hymenoptera','Lepidoptera']
o=pd.read_csv(R/'analysis/measured_resource_heights_v1/plot_order_counts.csv').set_index(['Plot','Stratum'])
for v in b.to_dict('records'):
    assert o.loc[(v['Plot'],'canopy'),'n_traps']==o.loc[(v['Plot'],'ground'),'n_traps']
b=b[['Plot','bat','genus','n','y','positive_plots']+f]
for alt,l in [('u','canopy'),('l','ground')]:
    for v in ord4+['Total_individuals','Clear_canopy_%']:
        b[alt+'_'+v]=b.Plot.map(o.xs(l,level='Stratum')[v])
save(b,'local_cases.csv')
# Logghe published body-size traits: anonymous size distribution by order, not captured size, no Trichoptera coverage.
a=P.parents[2]/'artifacts/interaction_v1/logghe_dwca.zip'
if len(sys.argv)>2:a=Path(sys.argv[2])
source.append(dict(file=a.name,sha256=sha(a.read_bytes()),size=a.stat().st_size,role='Logghe et al. DOI 10.15468/75g5z9; CC BY-NC 4.0 compiled prey-size prior'))
with zipfile.ZipFile(a) as z:
    tax=pd.read_csv(z.open('taxon.txt'),sep='\t',dtype={'id':str})
    m=pd.read_csv(z.open('measurementorfacts.txt'),sep='\t',dtype={'id':str})
    m=m[m.measurementType=='Body_size'].copy()
    assert m.measurementUnit.eq('mm').all() and m.id.is_unique
    m['size_mm']=pd.to_numeric(m.measurementValue,errors='coerce')
    m=tax[['id','order','scientificName']].merge(m[['id','size_mm']],on='id',validate='one_to_one')
    assert m.size_mm.gt(0).all()
    # 50 equal-probability quantiles to preserve distribution and avoid republishing original compiled trait records.
    probs=(np.arange(50)+.5)/50
    size=pd.DataFrame([dict(order=o,quantile=float(p),size_mm=float(s),source_species=len(g)) for o,g in m[m.order.isin(ord4)].groupby('order') for p,s in zip(probs,np.quantile(g.size_mm,probs))])
    save(size,'prey_size_quantiles.csv')
# Source geometry is not exact survey footprint; local 4-order retained share
a4=b.drop_duplicates('Plot')
print('macro',d.groupby('method').agg(pairs=('bat','size'),forests=('forest','nunique'),species=('bat','nunique'),events=('n','sum')).to_string())
print('GEDI quality',env.groupby('support').agg(shots=('shots','sum'),forests=('eligible','sum')).to_string())
print('local',len(b),b.bat.nunique(),b.Plot.nunique(),b.n.sum(), 'match4',a4[[c+'_'+q for c in ['u','l'] for q in ord4]].sum().sum(),a4[['u_Total_individuals','l_Total_individuals']].sum().sum())
(P/'source_receipts.json').write_text(json.dumps(source,indent=2)+'\n')
