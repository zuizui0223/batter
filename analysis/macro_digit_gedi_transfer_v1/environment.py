from pathlib import Path
import hashlib
import pandas as pd,numpy as np
O=Path(__file__).resolve().parent
cols=['pavd_z_'+str(i) for i in range(1,8)]
rows=[];receipt=[]
for s in pd.read_csv(O/'candidates.csv').itertuples():
 f=O/'raw'/(s.forest+'.csv.gz')
 if not f.exists():
  receipt.append([s.forest,'not_retrieved',0,'']);continue
 b=f.read_bytes();hash=hashlib.sha256(b).hexdigest()
 d=pd.read_csv(f,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 receipt.append([s.forest,'retrieved',len(d),hash])
 p=d[cols];dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 # Same 7-bin upper30 quality definition as PR expansion; new support requires all 7 finite.
 ok=d.l2b_quality_flag_rel3.eq(1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&np.isfinite(p).all(axis=1)&p.ge(0).all(axis=1)&p.sum(axis=1).gt(0)
 for lab,mask in [('primary',ok&(dist<=5)),('near',ok&(dist<=2)),('highQ',ok&(dist<=5)&(d.sensitivity>=.95)),('early',ok&(dist<=5)&(d.time<19723))]:
  h=d[mask];v=h[cols].to_numpy();n=len(v)
  r=dict(forest=s.forest,support=lab,shots=n,days=h.time.nunique(),eligible=n>=30 and h.time.nunique()>=2,raw_sha256=hash,raw_bins=7,lat=s.lat,lon=s.lon)
  if n>=2:
   six=v[:,:6];den=six.sum(1);valid=den>0
   u=six[valid]/den[valid,None];flank=np.minimum(six[:,:-2],six[:,2:])
   dips=np.divide(np.maximum(flank-six[:,1:-1],0),flank,out=np.zeros_like(flank),where=flank>0)
   r.update(lower=six[:,:2].mean(),middle=six[:,2:4].mean(),upper=six[:,4:6].mean(),pgap=h.pgap_theta.mean(),trough=dips.mean(),heterogeneity=np.sqrt(u.var(0,ddof=1).sum()) if len(u)>1 else np.nan,upper30=v[:,6].mean(),**{f'd{i*5}':v[:,i].mean() for i in range(7)})
  rows.append(r)
pd.DataFrame(receipt,columns=['forest','status','raw_unique_shots','sha256']).to_csv(O/'raw_receipts.csv',index=False)
cols_order=['forest','support','shots','days','eligible','raw_sha256','raw_bins','lat','lon','lower','middle','upper','pgap','trough','heterogeneity','upper30']+[f'd{i*5}' for i in range(7)]
pd.DataFrame(rows).reindex(columns=cols_order).to_csv(O/'environment_new.csv',index=False)
