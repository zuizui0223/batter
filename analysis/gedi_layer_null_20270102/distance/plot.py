import matplotlib.pyplot as plt,pandas as pd,numpy as np
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(1,2,figsize=(10.8,4.9),gridspec_kw={'width_ratios':[1,1.35]})
d=pd.read_csv('paired.csv').query("mode=='main' and area=='all' and base=='euclid'")
for a,keys,title,xlabel,names in zip(ax,[['gap_all','gap_same','gap_different'],['wing_observed','sonar_observed','joint_observed']],['A   Vertical separation','B   Upper minus lower diversity'],['MAE reduction (percentage points)','MAE reduction (Rao Q)'],[['All pairs','Within guild','Across guilds'],['Wing','Sonar','Combined']]):
 a.axvline(0,color='#798895',ls=':',lw=1)
 for j,(m,c,label) in enumerate([('direction','#006a65','Directional'),('weighted','#c16b26','Weighted Euclidean')]):
  h=d[d.alternative==m].set_index('target').loc[keys]
  w=100 if keys[0]=='gap_all' else 1
  for i,r in enumerate(h.itertuples()):
   y=i+(j-.5)*.24
   a.plot([r.lo*w,r.hi*w],[y,y],color=c,lw=1.6)
   a.scatter(r.gain_mae*w,y,s=30,color=c,label=label if not i else None)
 a.set_yticks(range(3),names);a.set_ylim(2.55,-.55);a.set_title(title,loc='left',weight='bold');a.set_xlabel(xlabel)
ax[1].legend(frameon=False,loc='lower left',bbox_to_anchor=(-.03,1.1),ncol=2)
fig.subplots_adjust(left=.116,right=.97,top=.76,bottom=.24,wspace=.39)
fig.text(.04,.93,'Can trait direction improve on Euclidean distance?',size=15,weight='bold')
fig.text(.04,.055,'28 forest groups held out in turn. Positive values indicate lower mean absolute error than ordinary Euclidean distance.\nLines show 95% paired bootstrap ranges across held-out forests. Diversity targets use the same trait scale for every model.',size=8.6)
fig.savefig('DistanceFD.pdf')
