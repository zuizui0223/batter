import matplotlib.pyplot as plt,numpy as np,pandas as pd
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.3),gridspec_kw={'width_ratios':[1,1.18]})
o=pd.read_csv('region_observed.csv').query("region!='mean' and scope=='aligned'")
for j,(case,c) in enumerate([('10_panel','#155a69'),('15_macro','#b1632e')]):
 s=o[o['sample']==case].set_index('region').loc[['west','north_east','south']]
 bars=a.barh(np.arange(3)+.17*(2*j-1),s.signed,height=.3,color=c,label=['10 forests, panel data','15 forests, macro data'][j])
 a.bar_label(bars,fmt='%+.1f',padding=3,fontsize=9)
a.axvline(0,color='#333',lw=.8)
a.set(yticks=range(3),yticklabels=['West','North-east','South'],xlim=(-46,31),xlabel='Change in gap (percentage points)')
a.invert_yaxis();a.legend(loc='upper center',bbox_to_anchor=(.5,-.21),ncol=2,fontsize=8,frameon=False)
a.set_title('A   Warmer and more wooded minus cooler',loc='left',fontsize=11,weight='bold')
v=pd.read_csv('region_tests.csv').query("scope=='stable' and region=='mean'")
for j,(case,c,m) in enumerate([('withinT','#155a69','o'),('within','#b1632e','s')]):
 t=v[v.model==case].set_index('scheme').loc[['main','west60','broad','longitude']]
 y=np.arange(4)+.12*(2*j-1)
 b.scatter(t.direction*100,y,color=c,label=['Temperature','Temperature + cover'][j],marker=m,s=46)
 for x,k in zip(t.direction*100,y):b.text(x+1,k,f'{x:.1f}',va='center',fontsize=9)
b.axvline(50,color='#999',ls='--',lw=1)
b.set(yticks=range(4),yticklabels=['3 blocks','West cut at 60° W','North / south','West / east'],xlim=(40,73),xlabel='Direction accuracy (%)')
b.invert_yaxis();b.legend(loc='upper center',bbox_to_anchor=(.5,-.21),ncol=2,fontsize=8,frameon=False)
b.set_title('B   Transfer of region-centered predictors',loc='left',fontsize=11,weight='bold')
for ax in [a,b]:
 ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=5)
fig.tight_layout(w_pad=2);fig.savefig('region.png',dpi=145)
