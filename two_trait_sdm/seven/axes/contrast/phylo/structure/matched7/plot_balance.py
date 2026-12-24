import pandas as pd,numpy as np,matplotlib.pyplot as plt
a=pd.read_csv('balanced_profiles.csv').query("scenario=='main'")
r=pd.read_csv('balanced_models.csv').query("case=='main' and model=='G_d30+D_gap7'")
fig,axes=plt.subplots(1,3,figsize=(11,4),gridspec_kw={'width_ratios':[1,1,1.2]})
fig.subplots_adjust(left=.07,right=.98,top=.75,bottom=.23,wspace=.44)
fig.text(.04,.9,'Canopy density and internal troughs across ten landscapes',fontsize=16,weight='bold')
colors=['#00776a','#aa4b23']
for ax,x,y,name in zip(axes,['d30','G_d30'],['gap7','D_gap7'],['A   Raw means','B   Balanced means']):
 ax.scatter(a[x],a[y],s=34,color='#315581')
 ax.set(xlim=(.008,.065),ylim=(.002,.046),xlabel='30–35 m PAVD (m²/m³)')
 ax.set_title(name,loc='left',weight='bold',fontsize=11)
 ax.text(.05,.90,'r = %.3f'%a[x].corr(a[y]),transform=ax.transAxes)
axes[0].set_ylabel('Relative trough depth')
ax=axes[-1];ax.axvline(0,color='0.5',ls=':')
for i,k in enumerate(['G_d30','D_gap7']):
 b=r[r.field==k].set_index('scenario').loc[['main','calibrated','overlap','coarse','block']]
 ax.errorbar(b.beta,np.arange(5)[::-1]+.11-i*.22,xerr=b.hi-b.beta,fmt='o',ms=4,color=colors[i],label=['Density','Trough'][i])
ax.set_yticks(range(5),['Blocks','Coarse','Overlap','Calibrated','Primary'])
ax.set_title('C   Joint PC1 interactions',loc='left',weight='bold',fontsize=11)
ax.set_xlabel('Log odds per SD × SD')
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.17),ncol=2,frameon=False,fontsize=9)
for ax in axes:
 ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=9)
fig.text(.05,.05,'Points in A and B are landscape means. Bars in C show approximate 95% intervals.',fontsize=9)
fig.savefig('balance.png',dpi=165);fig.savefig('small_balance.png',dpi=75)
