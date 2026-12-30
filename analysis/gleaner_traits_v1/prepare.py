import pandas as pd,numpy as np
d=pd.read_csv('../forest_wing_segments_v2/community.csv')
d=d[(d.diet_invertebrate_pct>=50)&d.foraging_group.isin(['animal_glean','aerial'])&~d.rank_only].copy()
d['g']=np.where(d.foraging_group=='animal_glean','G','A')
d['site']=d.forest+'_'+d.method
e=pd.read_csv('euro.csv')
h=pd.read_csv('measurements.csv')
a=pd.read_csv('../forest_sensory_motor_v3/audit.csv',index_col=0)
t=np.load('trees.npz');keys=pd.Index(t['keys']);C=t['C'];C=C/C[:,0,0][:,None,None]
old=np.load('../forest_wing_segments_v2/subset.npz')
assert np.array_equal(keys[:-3],old['keys']) and np.allclose(C[:,:-3,:-3],old['C']/old['C'][:,0,0][:,None,None])
r=d.drop_duplicates('bat').set_index('bat')[['g','foraging_group','mass_g','peak_frequency_khz','call_duration_ms','call_bandwidth_khz','digit3_over_digit5','diet_invertebrate_pct','forearm_mm']]
r=r.join(a[['ratio','MC','PH','source','mass','voice_low','voice_long','MC3','PP3','PD3','MC5','PP5','PD5']])
r['tree']=r.index.isin(keys)
r['band']=r.call_bandwidth_khz
for k,j in h.groupby('bat'):
 if k=='lophostoma_silvicola':j=j[j.signal=='H2']
 assert pd.isna(r.loc[k,'band'])
 r.loc[k,'band']=np.average(j.bandwidth,weights=j.n_calls)
z=e[e.bat=='myotis_crypticus'].set_index('trait')
assert z.loc['CallMaxFrequency','n']==z.loc['CallMinFrequency','n']==2045
r.loc['myotis_crypticus','band']=z.loc['CallMaxFrequency','value']-z.loc['CallMinFrequency','value']
r['width']=np.log(r.band)
r['low']=r.voice_low;r['long']=r.voice_long;r['hand']=r.ratio
r['alloc']=r.PH-r.MC;r['fa']=np.log(r.forearm_mm)
r['legacy']=r.index.isin(['tonatia_saurophila','pteronotus_parnellii'])
for k in ['tonatia_saurophila','myotis_crypticus','perimyotis_subflavus','cynomops_planirostris','pteronotus_parnellii']:
 r.loc[k,'mass']=np.log(r.loc[k,'mass_g'])
 r.loc[k,'low']=-np.log(r.loc[k,'peak_frequency_khz'])
 r.loc[k,'long']=np.log(r.loc[k,'call_duration_ms'])
for k,l3,l5 in [('tonatia_saurophila',107.66,83.31),('pteronotus_parnellii',95.4,73.46)]:
 r.loc[k,'hand']=np.log(l3/l5)
c=e[e.ref=='CACCHI'].pivot(index='bat',columns='trait',values='value')
r['cacchi']=np.log(c.ThirdDigitLength/c.FifthDigitLength)
for name,tname in [('low','CallPeakFrequency'),('long','CallDuration'),('width','CallBandwidth')]:
 v=e[(e.trait==tname)&(e.method=='free-flight')].groupby('bat').value.median()
 r['euro_'+name]=np.log(v)*(-1 if name=='low' else 1)
r.to_csv('audit.csv')
x=d[['bat','site','forest','method','n','count_lower','count_upper','upper_share']].join(r,on='bat')
if __name__=='__main__':
 print(r.groupby('g')[['mass','low','long','call_bandwidth_khz','band','ratio','hand','alloc','cacchi']].count())
 print(r[r.g=='G'][['tree','low','hand','band','source']])
 print(x[x.g=='G'].groupby('site').size())
