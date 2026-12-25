import matplotlib.pyplot as plt
import numpy as np,pandas as pd
o=pd.read_csv('orders.csv').query("scope=='complete'")
g=pd.read_csv('gaps.csv').query("scope=='stable' and method=='capture'").set_index('model')
fig,ax=plt.subplots(1,3,figsize=(11.5,3.45))
for i,(k,c) in enumerate([('capture','#006c68'),('acoustic','#af572a')]):
 a=ax[0];v=o[o.method==k].set_index('model').loc[['history','fixed','joint']].forest_accuracy*100
 a.bar_label(a.barh(np.arange(3)+.17*(1-2*i),v,.31,color=c,label=k.capitalize()),fmt='%.1f',padding=3,fontsize=9)
a.set(yticks=np.arange(3),yticklabels=['History','+ Traits','+ GEDI'],xlim=(0,107),xticks=[0,50,100])
a.invert_yaxis();a.legend(loc='upper center',bbox_to_anchor=(.48,-.1),frameon=False,ncol=2,fontsize=9)
a.set_title('A   Order accuracy (%)',loc='left')
v=g.loc[['fixed','upper','gap','profile','joint']]
for a,col,title,xlim in zip(ax[1:],['direction','mae'],['B   Gap direction (%)','C   Gap error (points)'],[(0,65),(0,30)]):
 a.bar_label(a.barh(range(5),v[col]*100,.64,color=['#8a9295']+['#006c68']*4),fmt='%.1f',padding=3,fontsize=9)
 a.set(yticks=range(5),yticklabels=['Fixed','30–35 m','Gaps','Profile','Joint'],xlim=xlim)
 a.invert_yaxis();a.set_title(title,loc='left');a.axvline(v[col].iloc[0]*100,ls=':',color='#344754',lw=1)
for a in ax:
 a.spines[:].set_visible(False);a.tick_params(length=0,pad=4)
fig.text(.67,.045,'B–C   Captures, 45 forest pairs with conserved order',ha='center',fontsize=10)
fig.tight_layout(w_pad=2)
fig.savefig('rank7.png',dpi=140)
