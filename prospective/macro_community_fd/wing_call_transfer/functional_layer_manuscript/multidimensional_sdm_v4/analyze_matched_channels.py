"""MD4B2: support-restricted descriptive paired observation-channel contrast."""
import sys, hashlib, io, zipfile, json
from pathlib import Path
import numpy as np
import pandas as pd
p=Path(sys.argv[1]); out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
assert sha(p.read_bytes())=='e8442fb5aecc95de5084cffd780c8dd2c2b771aae56286ea894663f6c6a97ad5'
with zipfile.ZipFile(p) as z:
 assert z.testzip() is None
 def read(n,h):
  b=z.read(n);assert sha(b)==h
  with zipfile.ZipFile(io.BytesIO(b)) as w:assert w.testzip() is None
  return pd.read_excel(io.BytesIO(b),sheet_name=1)
 a=read('Acoustic_dataset.xlsx','13614c55016a33b91ccc8136c466deaad9eb1b7094ffc42e0e28809292b765df')
 t=read('Trajectory_measurements_dataset.xlsx','cde838574cfc3e06afea9920886855ee18d69ab69f96f4c3063c57d2188f7fd0')
 c=read('Call_measurement_dataset.xlsx','a208d7c081fbe4da3d248a22fb5fc29e84816324a8dd3ce56acb3808266d3f70')
assert (len(a),len(t),len(c))==(2484,1167,900)
cols=['Ppip','Ppyg','Myotis','Nyc','Bbarb','Pnat','Paur']; assert a[cols].notna().all().all() and (a[cols]>=0).all().all()
a['passes']=a[cols].sum(axis=1)
keys=['Site','Night','Block'];t=t.rename(columns={'Time block':'Block','Deterrent treatment':'Deterrent'})
letters='ABCDEFGHIJKL'; tr={b:('Control' if i%2==0 else 'Deterrent') for i,b in enumerate(letters)}
assert (a.Block.map(tr)==a.Deterrent).all() and (t.Block.map(tr)==t.Deterrent).all()
assert (a.Min==a.Block.map({b:f'{i*5}to{(i+1)*5}' for i,b in enumerate(letters)})).all()
A=a.groupby(keys).agg(A=('passes','sum'),nA=('passes','size'));T=t.groupby(keys).size().rename('T')
idx=pd.MultiIndex.from_product([[1,2,3],[1,2,3],list(letters)],names=keys)
H=A.join(T,how='outer').reindex(idx).reset_index()
H['valid_A']=H.nA.eq(23);H['explicit_T']=H['T'].notna(); H['valid_A_night']=H.groupby(['Site','Night']).valid_A.transform('all')
assert len(H)==108 and H.valid_A.sum()==100 and H.valid_A_night.sum()==96
assert H.loc[~H.valid_A_night,['Site','Night']].drop_duplicates().values.tolist()==[[2,1]]
rows=[]
for (s,n),g in H.groupby(['Site','Night']):
 g=g.set_index('Block')
 for i in range(6):
  b0,b1=letters[2*i:2*i+2];x,y=g.loc[b0],g.loc[b1]
  validA=bool(x.valid_A and y.valid_A); validT=bool(x.explicit_T and y.explicit_T);goodnight=bool(x.valid_A_night and y.valid_A_night)
  rows.append({'Site':s,'Night':n,'pair':b0+b1,'acoustic_C':x.A,'acoustic_D':y.A,'acoustic_rows_C':x.nA,'acoustic_rows_D':y.nA,'thermal_C':x['T'],'thermal_D':y['T'],'valid_A':validA,'explicit_T':validT,'complete_A_night':goodnight})
B=pd.DataFrame(rows);assert len(B)==54
B.to_csv(out/'pair_support.csv',index=False);H.to_csv(out/'halfblock_support.csv',index=False)
def diag(q,name,assume_zero=False):
 q=q.copy(); assert q.valid_A.all()
 if assume_zero:q[['thermal_C','thermal_D']]=q[['thermal_C','thermal_D']].fillna(0)
 else:assert q.explicit_T.all()
 for m in ['acoustic','thermal']:
  q['log_'+m]=np.log((q[m+'_D']+.5)/(q[m+'_C']+.5))
 q['delta']=q.log_acoustic-q.log_thermal
 night=q.groupby(['Site','Night']).agg(pairs=('pair','size'),log_acoustic=('log_acoustic','mean'),log_thermal=('log_thermal','mean'),delta=('delta','mean')).reset_index()
 site=night.groupby('Site')[['log_acoustic','log_thermal','delta']].mean()
 eq=site.mean();en=night[['log_acoustic','log_thermal','delta']].mean()
 totals={m:{arm:int(q[m+'_'+arm].sum()) for arm in ['C','D']} for m in ['acoustic','thermal']}
 ratios={m:totals[m]['D']/totals[m]['C'] for m in totals}; assert np.isclose(eq.delta,eq.log_acoustic-eq.log_thermal)
 # Independent direct multiplication of block ratio-of-ratios, within each night
 for (s,n),v in q.groupby(['Site','Night']):
  ratio=(v.acoustic_D+.5)*(v.thermal_C+.5)/((v.acoustic_C+.5)*(v.thermal_D+.5))
  direct=np.prod(ratio)**(1/len(ratio));calc=np.exp(night.loc[(night.Site==s)&(night.Night==n),'delta'].iloc[0]);assert abs(direct-calc)<1e-12
 # Uncorrected night-total sensitivity on identical support (if counts positive).
 nt=q.groupby(['Site','Night'])[['acoustic_C','acoustic_D','thermal_C','thermal_D']].sum()
 ok=(nt>0).all(axis=1);nt=nt.loc[ok].copy();nt['log_acoustic']=np.log(nt.acoustic_D/nt.acoustic_C);nt['log_thermal']=np.log(nt.thermal_D/nt.thermal_C);nt['delta']=nt.log_acoustic-nt.log_thermal
 nt_eq=nt.groupby('Site')[['log_acoustic','log_thermal','delta']].mean().mean() if len(nt) else None
 q.to_csv(out/(name+'_pairs.csv'),index=False);night.to_csv(out/(name+'_nights.csv'),index=False)
 return {'pairs':len(q),'nights':len(night),'sites':len(site),'counts':totals,'pooled_ratios':ratios,'pooled_ratio_of_ratios':ratios['acoustic']/ratios['thermal'],'equal_site_ratios':np.exp(eq).to_dict(),'equal_night_ratios':np.exp(en).to_dict(),'positive_nights':int((night.delta>0).sum()),'positive_sites':int((site.delta>0).sum()),'site_ratios':{str(k):float(np.exp(v)) for k,v in site.delta.items()},'night_ratios':[{'site':int(r.Site),'night':int(r.Night),'pairs':int(r.pairs),'acoustic':float(np.exp(r.log_acoustic)),'thermal':float(np.exp(r.log_thermal)),'ratio_of_ratios':float(np.exp(r.delta))} for r in night.itertuples()],'leave_one_site_ratio_range':[float(np.exp(min(site.drop(index=s).delta.mean() for s in site.index))),float(np.exp(max(site.drop(index=s).delta.mean() for s in site.index)))],'uncorrected_night_total':{'nights':int(len(nt)),'equal_site_ratios':np.exp(nt_eq).to_dict() if nt_eq is not None else None}}
R={'status':'PRIMARY_SUPPORT_STOP_SECONDARY_DIAGNOSTIC_COMPLETE','input_sha256':sha(p.read_bytes()),'calibrated_detection':False,'expected_pairs':54,'label_valid_pairs':int(B.valid_A.sum()),'explicit_thermal_pairs':int(B.explicit_T.sum()),'strict_both_pairs':int((B.valid_A&B.explicit_T).sum()),'complete_acoustic_nights':int(H.valid_A_night.sum()/12),'acoustic_halfblock_row_counts':{str(k):int(v) for k,v in H.nA.fillna(0).value_counts().items()},'missing_thermal_halfblocks':int((~H.explicit_T).sum()),'all_counts':{'acoustic':a.groupby('Deterrent').passes.sum().to_dict(),'thermal':t.groupby('Deterrent').size().to_dict()},'paired_diagnostic':diag(B.loc[B.valid_A&B.explicit_T],'explicit_pairs'),'complete_night_guard':diag(B.loc[B.valid_A&B.explicit_T&B.complete_A_night],'complete_night_guard'),'assumed_zero_sensitivity':diag(B.loc[B.valid_A&B.complete_A_night],'assumed_zero',True),'thermal_geometry':t.groupby('Deterrent')[['Distance (m)','Height (m)','Speed (m/s)','Tortuosity value']].mean().to_dict()}
# Call table schema admission: no event-level join keys; sequences within the sampled call table only.
R['call_table']={'rows':len(c),'missing_call_in_sequence':int(c['Call in sequence'].isna().sum()),'has_trajectory_id':False,'has_explicit_acoustic_nondetection':False}
(out/'result.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n');print(json.dumps(R,indent=2,allow_nan=False))
