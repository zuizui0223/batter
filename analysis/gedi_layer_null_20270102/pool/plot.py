import pandas as pd,numpy as np,matplotlib.pyplot as plt
u=pd.read_csv('unique.csv').query('metric=="high" and subset=="similar"').set_index('null')
x=pd.read_csv('exclusion.csv').query('subset=="all" and metric=="high"').set_index('null')
v=pd.read_csv('vertical.csv').query('model=="pool" and subset in ["all","both","food_only"]').set_index(['subset','response'])
assert u.loc['fixed_final','pairs']+pd.read_csv('unique.csv').iloc[1].pairs==355
assert v.loc[('all','rank'),'pairs']==56
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(1,3,figsize=(12,4.8))
fig.subplots_adjust(left=.055,right=.98,top=.73,bottom=.27,wspace=.34)
fig.text(.05,.905,'From a regional species pool to vertical sorting',weight='bold',fontsize=18)
fig.text(.05,.83,'A   Within-guild pairs in 19 forests                                     B–C   Pairs with matched partner-unrecorded comparisons in 15 forests',fontsize=10)
a=ax[0];a.set_title('A   Similar pairs among records (%)',fontsize=10)
for i,k in enumerate(['climate_final','fixed_final']):
 r=x.loc[k];a.plot([i,i],100*r[['q025','q975']].astype(float),lw=4,color='#557799');a.scatter(i,r.expected*100,c='#142943',zorder=3)
a.axhline(100*r.observed,c='#b74c2a',ls='--');a.text(-.25,71,'Observed 67.4%',color='#b74c2a')
a.set(xlim=(-.45,1.45),ylim=(40,76),xticks=[0,1],xticklabels=['Climate','+ Incidence'])
for j,(k,title) in enumerate([('rank','B   Change in rank agreement'),('gap','C   Change in absolute gap')]):
 a=ax[j+1];a.axhline(0,c='#8393a3',lw=1);a.set_title(title,fontsize=10)
 for i,g in enumerate(['all','both','food_only']):
  h=v.loc[(g,k)];a.errorbar(i,100*h.beta,yerr=100*(h.hi-h.beta),fmt='o',color='#12776d',capsize=4)
 a.set(xticks=[0,1,2],xticklabels=['All\n56','Both high\n21','Diet only\n17'],xlim=(-.45,2.45),ylabel='Percentage points')
fig.text(.05,.11,'A   Means and 95% simulation envelopes. B–C   Forest jackknife intervals. High similarity requires both scores ≥0.8.',fontsize=9)
fig.text(.05,.055,'Co-recording is conditional on the method and range mask. Non-detection does not imply competitive exclusion.',fontsize=9)
fig.savefig('PoolSorting.pdf')
