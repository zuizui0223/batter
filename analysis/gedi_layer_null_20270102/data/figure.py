import pandas as pd,numpy as np,matplotlib.pyplot as plt
v=pd.read_csv('interaction_pairs.csv')
v=v[v.same].copy()
a=pd.read_csv('interaction_results.csv');b=pd.read_csv('robust.csv')
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,(x,y)=plt.subplots(1,2,figsize=(11.7,5.1),gridspec_kw={'width_ratios':[1,1.35]})
fig.subplots_adjust(left=.08,right=.97,bottom=.24,top=.76,wspace=.67)
fig.text(.055,.91,'Vertical separation and trait distance within foraging guilds',size=17,weight='bold')
fig.text(.055,.84,'A   Acoustic distance thirds  |  133 pairs',weight='bold')
fig.text(.51,.84,'B   Change in separation per unit of trait distance',weight='bold')
for i,(_,z) in enumerate(v.groupby(pd.qcut(v.dsound,3),observed=True)):
 vals=np.array([abs(z.co-z.delta).mean(),abs(z.co).mean()])*100
 x.plot([i-.14,i+.14],vals,c='#98aab3',lw=2)
 for j,c in enumerate(['#60617d','#007d72']):
  x.scatter(i-.14+.28*j,vals[j],s=55,color=c,label=['Partner unrecorded (estimated)','Co-recorded'][j] if not i else None)
  x.text(i-.14+.28*j,vals[j]+.8,f'{vals[j]:.1f}',ha='center',fontsize=9)
x.set(ylim=(15,36),xlim=(-.5,2.5),ylabel='Absolute upper-use gap (percentage points)',xticks=[0,1,2],xticklabels=['Small','Medium','Large'])
x.legend(loc='lower left',frameon=False,fontsize=8)
y.axvline(0,c='.6',lw=1)
labels=[]
for i,(df,m,key,name) in enumerate([(a,'same','distance_dwing','Wing digits'),(a,'same','distance_dsound','Acoustics'),(b,'capture','distance_dsound','Acoustics | nets'),(b,'capture','split_dlow','Frequency | nets'),(b,'capture','split_dlong','Duration | nets'),(b,'both','distance_dsound','Acoustics | nets, ≥4 refs')]):
 r=df[(df.model==m)&(df.term==key)].iloc[0]
 y.errorbar(r.beta*100,-i,xerr=(r.hi-r.beta)*100,fmt='o',capsize=3,color='#007d72' if i<2 else '#60617d')
 labels.append(name)
y.set(yticks=-np.arange(6),yticklabels=labels,ylim=(-5.7,.7),xlabel='Interaction estimate (percentage points)')
fig.text(.055,.07,'A  Unadjusted group means after reference-species correction.   B  Adjusted estimates and forest jackknife 95% intervals.',size=9)
fig.text(.055,.03,'Grey-purple estimates in B are exploratory subsets. Non-detection does not establish absence. Positive values indicate a more positive gap change.',size=8)
fig.savefig('BatTraitInteraction.pdf')
