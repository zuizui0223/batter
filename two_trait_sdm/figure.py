import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib.colors import Normalize
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a4acb1','text.color':'#162d3b','axes.labelcolor':'#162d3b'})
d=pd.read_csv('performance.csv')
fig,aa=plt.subplots(2,2,figsize=(10,6.8),layout='constrained')
for i,m in enumerate(['capture','acoustic']):
 a=aa[0,i]
 models=['common','digit_only','band_only','joint','history']
 for j,s in enumerate(['main','novel']):
  v=d[(d.method==m)&(d.setting==s)].set_index('model').loc[models].mae*100
  a.barh(np.arange(5)+j*.36,v,height=.33,color=['#146665','#da8838'][j],label=['Forest held out','Forest and focal species held out'][j])
 a.set_yticks(np.arange(5)+.18,['Common','D3/D5','Bandwidth','Both traits','History'])
 a.set_xlim(0,36);a.invert_yaxis();a.set_xlabel('Mean absolute error (percentage points)')
 a.set_title(['A   Capture     |     18 forests','B   Acoustic activity     |     9 forests'][i],loc='left',fontweight='bold')
 if i==0:a.legend(fontsize=8,loc='lower center',bbox_to_anchor=(.5,-.43),ncol=2,frameon=False)
c=np.load('cube.npz');q=c['score'];lat,lon=c['coordinates'].T
assert q.shape==(17007,18,2) and np.isfinite(q[:,:,0]).sum()==257173
for i,a in enumerate(aa[1]):
 ix=list(c['species']).index('carollia_perspicillata')
 sc=a.scatter(lon,lat,c=q[:,ix,i],s=3,cmap='viridis',norm=Normalize(0,.6),marker='s',linewidths=0)
 a.set_title(['C   Lower stratum','D   Upper stratum'][i]+'   |   C. perspicillata',loc='left',fontweight='bold')
 a.set(xlabel='Longitude (°)',ylabel='Latitude (°)',xlim=(-79,-40),ylim=(-28,11))
 a.set_aspect('equal')
fig.colorbar(sc,ax=aa[1,:],label='Relative layer score',shrink=.84)
fig.savefig('figure.png',dpi=190)
fig.savefig('preview.png',dpi=78)
