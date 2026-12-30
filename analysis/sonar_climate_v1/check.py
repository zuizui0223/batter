from physics import *
R=np.load('ranges.npz');W=np.load('era_sample.npz')
data=W['values'].astype(float)
z=pd.read_csv('warm.csv',index_col=0);assert np.array_equal(z.index,R['keys'])
i,j=np.where(data[:,:,0]>=283.15)
print('cells, warm samples, observations',len(R['lon']),len(i),z.N.sum())
assert len(z)==369 and len(i)==sum([np.sum(m[:,:,0]>=283.15) for m in np.split(data,3)])
print('warm cell coverage', (z.active_cells/z.cells).describe())
print(z[['RH','T','P','abs','range','benefit','freq']].describe().round(3))
z['quartile']=pd.qcut(z.rain,4,labels=['dry','mid1','mid2','wet'])
cols=['rain','T','RH','P','freq','abs25','abs50','range25','range50','benefit','range','abs','cells']
q=z.groupby('quartile',observed=True)[cols].mean();print(q.T.round(3));q.to_csv('quartiles.csv')
s=pd.DataFrame(dict(zip(['species','family','region','frequency_kHz','annual_rain_sqrt','night_C','RH_pct','p_hPa','absorption_dB_m','distance_m','range25_m','range50_m','advantage_m','cells','warm_cells','warm_samples'],[z.index,z.family,z.realm,z.freq,z.rain,z['T'],z.RH,z.P,z['abs'],z.range,z.range25,z.range50,z.benefit,z.cells,z.active_cells,z.N])))
errs=[]
for k,m in enumerate(R['mask']):
 t,td,p=data[i[m[j]],j[m[j]]].T
 assert len(t)==z.N.iloc[k]
 a=absorption(z.freq.iloc[k]*1000,t,td,p)
 errs.append([a.mean(),solve(a).mean()])
s['exact_abs']=np.asarray(errs)[:,0];s['exact_range']=np.asarray(errs)[:,1]
print('interpolation max',abs(s.exact_range-s.distance_m).max())
s.to_csv('species.csv',index=False,float_format='%.7g')
assert np.isfinite(s.exact_range).all() and (z.range25>z.range50).all()
for rh,expected in [(30,[.597637,1.266105]),(70,[.420158,1.735484])]:
 td=273.16/((4.6151-np.log10(rh*.01*sat(293.15)))/6.8346)**(1/1.261)
 assert np.allclose(absorption(np.array([20000,50000]),293.15,td,101325),expected,atol=.00001)
