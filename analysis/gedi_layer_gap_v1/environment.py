"""Extract a common six-bin environment from existing frozen GEDI footprints."""
from pathlib import Path
import sys,zipfile,io,hashlib
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent; A=O.parent/'gedi_multilayer_expansion_v1'
z=zipfile.ZipFile(sys.argv[1] if len(sys.argv)>1 else O.parents[2]/'gedi_archive/🦇/BatVertical_footprints_v1.zip')
s=pd.read_csv(z.open('sites.csv'))[['forest','lat','lon']]
s2=pd.read_csv(A/'candidates.csv')[['forest','lat','lon']]
base=pd.read_csv(A/'environment_combined.csv').set_index('forest')
cols=['pavd_z_'+str(i) for i in range(1,7)]
rows=[]
for srow in pd.concat([s,s2]).itertuples():
    f=srow.forest
    b=z.read(f+'.csv.gz') if f in set(s.forest) else (A/(f+'.csv.gz')).read_bytes()
    d=pd.read_csv(io.BytesIO(b),compression='gzip',dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
    p=d[cols]; dist=111.2*np.hypot(d.latitude-srow.lat,(d.longitude-srow.lon)*np.cos(np.deg2rad(srow.lat)))
    ok=d.l2b_quality_flag_rel3.eq(1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&np.isfinite(p).all(axis=1)&p.ge(0).all(axis=1)&p.sum(axis=1).gt(0)
    for lab,mask in [('primary',ok&(dist<=5)),('near',ok&(dist<=2)),('highQ',ok&(dist<=5)&(d.sensitivity>=.95)),('early',ok&(dist<=5)&(d.time<19723))]:
        h=d[mask];v=h[cols].to_numpy();n=len(v)
        row=dict(forest=f,support=lab,shots=n,days=h.time.nunique(),eligible=n>=30 and h.time.nunique()>=2,raw_sha256=hashlib.sha256(b).hexdigest(),raw_bins=sum(c.startswith('pavd_z_') for c in d.columns),lat=srow.lat,lon=srow.lon)
        if n>=2:
            u=v/v.sum(axis=1)[:,None]
            flank=np.minimum(v[:,:-2],v[:,2:])
            dips=np.divide(np.maximum(flank-v[:,1:-1],0),flank,out=np.zeros_like(flank),where=flank>0)
            row.update(lower=v[:,:2].mean(),middle=v[:,2:4].mean(),upper=v[:,4:6].mean(),pgap=h.pgap_theta.mean(),trough=dips.mean(),heterogeneity=np.sqrt(u.var(0,ddof=1).sum()),**{f'd{i*5}':v[:,i].mean() for i in range(6)})
        row['upper30']=base.loc[f,'upper30'] if lab=='primary' else np.nan
        rows.append(row)
a=pd.DataFrame(rows);a.to_csv(O/'environment.csv',index=False)
p=a[a.support.eq('primary')&a.eligible].set_index('forest');p1=p.join(base[['shots']],rsuffix='_parent')
p1[['shots','shots_parent']].to_csv(O/'shot_comparison.csv')
cols=['upper30','lower','middle','upper','pgap','trough','heterogeneity']+[f'd{i*5}' for i in range(6)]
p[cols].corr().to_csv(O/'environment_correlation.csv')
pd.DataFrame({'mean':p[cols].mean(),'sd':p[cols].std()}).to_csv(O/'environment_scale.csv')
