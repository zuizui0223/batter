import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False})
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.7),gridspec_kw={'width_ratios':[1,1.42]})
v=pd.read_csv('wing_bins.csv').query('high')
x=np.arange(3)
teal='#006F68'; gray='#8994A0'
a.bar(x-.17,v.rate*100,.34,color=teal,label='Observed')
a.bar(x+.17,v.expected*100,.34,color=gray,label='Expected')
a.set_xticks(x,[f'{k}\n{n} pairs' for k,n in zip(['<0.5','0.5 to <1','≥1'],v.pairs)])
a.set_ylim(0,50);a.set_ylabel('Co-recording rate (%)');a.legend(frameon=False,ncol=2,loc='upper center',fontsize=8)
a.set_xlabel('Absolute wing digit ratio difference (SD)')
a.set_title('A   Similar diet and calls',loc='left',fontweight='bold')
o=pd.read_csv('interaction.csv').query("term=='interaction' and null=='fixed'").set_index('model')
labels={'full':'Forest weighted','GEDI':'All 19 forests','species_FE':'Species effects','opportunity':'Opportunity weighted','pair':'Pair weighted','capture':'Capture','acoustic':'Acoustic'}
b.axvline(0,color='#333333',linewidth=.7)
for i,k in enumerate(labels):
 r=o.loc[k]
 b.plot([r.null025,r.null975],[i,i],color=gray,lw=3)
 b.scatter(r.null_mean,i,c='white',edgecolors=gray,zorder=3)
 b.scatter(r.slope,i,c=teal,zorder=4)
b.set_yticks(range(len(labels)),list(labels.values()));b.set_ylim(7.8,-.65)
b.legend(handles=[Line2D([],[],marker='o',color=teal,ls='',label='Observed'),Line2D([],[],color=gray,marker='o',mfc='white',label='Null mean and 95% range')],loc='lower left',ncol=2,frameon=False,fontsize=8)
b.set_title('B   Wing difference × similarity',loc='left',fontweight='bold')
b.set_xlabel('Slope difference (percentage points per SD)')
fig.subplots_adjust(left=.08,right=.98,wspace=.66,bottom=.26,top=.84)
fig.text(.08,.945,'Does wing divergence predict co-recording among similar bats?',fontsize=14,fontweight='bold')
fig.text(.08,.04,'A   Pooled opportunities, 18 forest groups.   B   Similar minus other pairs. Null draws preserve species incidence and guild richness.\nPositive departures from the null support the proposed advantage. Null ranges are not confidence intervals.',fontsize=8)
fig.savefig('WingInteraction.pdf')
