import matplotlib.pyplot as plt,numpy as np,pandas as pd
v=pd.read_csv('thermal_partial.csv').query("scheme=='main' and axes==2 and scope=='stable' and omitted=='none'")
s=pd.read_csv('thermal_scores.csv').query("model=='seven' and scheme=='main' and case=='primary' and scope=='stable'").set_index('region').loc[['north_east','south','west','mean']]
fig,(a,b)=plt.subplots(1,2,figsize=(10.3,3.65))
col='#12685f'
a.axvline(0,color='gray',lw=.8)
bars=a.barh(range(3),v.slope,height=.43,color=[col,col,'#b25d35'])
a.bar_label(bars,fmt='%+.2f',padding=4)
a.set(yticks=range(3),yticklabels=['Site DEM','Climate grid','Both'],xlim=(-7.4,2.7),xlabel='Upper-share gap change (points per °C)')
a.set_title('A    Adjusted association, 15 forests',fontsize=11,weight='bold',loc='left')
b.axvline(0,color='gray',lw=.8)
for k,(key,c,label) in enumerate([('mae0','#999999','Controls'),('maeT',col,'Controls + temperature')]):
 x=s.fixed-s[key]
 bars=b.barh(np.arange(4)+.16*(2*k-1),x,height=.29,color=c,label=label)
 b.bar_label(bars,fmt='%+.1f',padding=3,fontsize=9)
b.set(yticks=range(4),yticklabels=['North-east','South','West','Mean'],xlim=(-18,5),xlabel='MAE reduction vs fixed spacing (points)')
b.set_title('B    Held-region prediction, 10 forests',fontsize=11,weight='bold',loc='left')
b.legend(loc='upper center',bbox_to_anchor=(.5,-.2),frameon=False,ncol=2,fontsize=9)
for ax in (a,b):
 ax.invert_yaxis();ax.tick_params(length=0,pad=4);ax.spines[:].set_visible(False)
fig.tight_layout(w_pad=3)
fig.savefig('thermal.png',dpi=150,bbox_inches='tight')
