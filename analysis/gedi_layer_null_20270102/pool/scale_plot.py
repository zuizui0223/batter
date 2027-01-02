import matplotlib.pyplot as plt,pandas as pd,numpy as np
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
o=pd.read_csv('scale_sites.csv')
fig,axs=plt.subplots(2,2,figsize=(9.6,6.6),sharex=True,sharey=True)
for i,label in enumerate(['climate','fixed']):
 for j,t in enumerate(['wing','long']):
  ax=axs[i,j]
  a=o[(o.null==label)&(o.trait==t)]
  x=a.H0-a.H;y=a.V-a.V0
  z=a.clustered&a.separated
  ax.fill_between([0,.67],0,.235,color='#e2f2ed')
  ax.axhline(0,c='#859196',lw=.8);ax.axvline(0,c='#859196',lw=.8)
  ax.scatter(x,y,c=np.where(z,'#006a60','#6a7094'),edgecolors='white',s=45,lw=.55)
  ax.text(.04,.88,f'{z.sum()} / 19',transform=ax.transAxes,ha='left',color='#00584f',weight='bold')
  if i==0:ax.set_title(['Wing digit ratio','Call duration'][j],size=12,weight='bold')
  if j==0:ax.set_ylabel(['Climate pool','Incidence fixed'][i]+'\nVertical sorting')
  print(t,label,x.min(),x.max(),y.min(),y.max())
fig.subplots_adjust(left=.12,right=.97,bottom=.19,top=.86,hspace=.12,wspace=.08)
fig.text(.12,.95,'Do similar communities also show vertical sorting?',size=15,weight='bold')
fig.text(.54,.11,'Horizontal clustering (expected − observed mean trait distance)',ha='center')
fig.text(.12,.026,'Each point represents one forest group. Green points meet both directional predictions, not individual significance tests.\nVertical sorting is the excess covariance of absolute differences in trait and upper-layer use within foraging guilds.',size=8)
fig.savefig('ForestScales.pdf')
