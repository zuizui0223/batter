import matplotlib.pyplot as plt
import pandas as pd,numpy as np
b=pd.read_csv('bands.csv')
fig,ax=plt.subplots(1,2,figsize=(11,5.1))
fig.subplots_adjust(top=.73,bottom=.26,left=.08,right=.96,wspace=.24)
fig.text(.055,.91,'Do more similar bats sort more strongly by wing shape?',fontsize=17,weight='bold')
fig.text(.055,.83,'133 within-guild pairs   /   26 survey groups   /   Joint similarity = diet overlap × acoustic similarity',fontsize=11)
for a,k,title in zip(ax,['rank','gap'],['A   Wing-predicted order (%)','B   Absolute gap (percentage points)']):
 a.set_title(title,loc='left',fontweight='bold')
 for i in range(3):
  v=b.loc[i,[k+'0',k+'1']].values.astype(float)*100
  a.plot([i-.18,i+.18],v,lw=2,color='#aac6c4')
  for j,c in enumerate(['#536782','#007d70']):
   x=i-.18+.36*j
   a.scatter(x,v[j],color=c,s=64,label=(['Partner unrecorded (estimated)','Co-recorded'][j] if not i else None))
   a.text(x,v[j]+(2 if k=='rank' else .9),f'{v[j]:.1f}',ha='center',fontsize=10)
 a.set(xlim=(-.5,2.5),ylim=(48,88) if k=='rank' else (16,34),xticks=range(3),xticklabels=['Low (45)','Middle (44)','High (44)'])
 a.spines[['top','right']].set_visible(False)
 a.grid(axis='y',alpha=.18)
fig.legend(*ax[0].get_legend_handles_labels(),ncol=2,frameon=False,loc='lower left',bbox_to_anchor=(.055,.085))
fig.text(.055,.045,'Descriptive thirds. Forest reference adjustment only. Non-detection does not establish absence. No clear quadratic effect.',fontsize=9)
fig.savefig('BatJointSimilarity.pdf')
