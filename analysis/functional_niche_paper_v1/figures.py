import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'bat48','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'text.color':'#172e42','axes.labelcolor':'#172e42','xtick.color':'#345','ytick.color':'#345'})
def save(name):
 plt.savefig(name+'.svg',bbox_inches='tight',metadata={'Date':None});plt.close()
fig,axs=plt.subplots(1,3,figsize=(10,3.4),sharey=True,layout='constrained')
a=pd.read_csv('axes.csv');c=['#265d87','#be582d','#138076']
for j,(k,label) in enumerate(zip(['size','sonar','wing'],['Body dimensions','Calls','Handwing'])):
 ax=axs[j];r=a[(a.panel=='core')&(a.block==k)]
 ax.barh(np.arange(4),r.unique*100,color=c[j],height=.51,zorder=2)
 for i,(x,q) in enumerate(zip(r.unique*100,r.q)):ax.text(x+.65,i,f'{x:.1f}'+(' *' if q<.05 else ''),va='center',size=10)
 ax.set(xlim=(0,39),xticks=[0,10,20,30],yticks=range(4),yticklabels=['Dryness','Low tree cover','Plant diet','Upper use'],ylim=(3.6,-.6))
 ax.grid(axis='x',alpha=.2);ax.set_title(label,fontweight='bold',color=c[j]);ax.tick_params(axis='y',length=0)
fig.supxlabel('Unique contribution (% of residual variation after sampling and geographic controls)',fontsize=11)
save('Fig1')
s=pd.read_csv('slopes.csv');s=s[s.panel=='core']
fig,axs=plt.subplots(1,2,figsize=(9,4),layout='constrained',sharey=True)
for j,(ax,k) in enumerate(zip(axs,['plant_share','upper'])):
 u=s[s.axis==k];ax.axvline(0,color='#99aabb',ls='--')
 for i,(_,row) in enumerate(u.iterrows()):ax.errorbar(row.beta,i,xerr=2.0301*row.se,fmt='o',color=c[i//2],capsize=3,lw=2)
 ax.set(yticks=range(6),yticklabels=['Body mass','Forearm length','Low peak frequency','Call duration','Digit III/V','Phalangeal allocation'],ylim=(5.6,-.6),xlim=(-2,2))
 ax.set_title(['Plant diet','Upper use'][j],fontweight='bold');ax.grid(axis='x',alpha=.15);ax.tick_params(axis='y',length=0)
fig.supxlabel('Standardized slope and nominal 95% interval',fontsize=11)
save('Fig2')
r=pd.read_csv('acoustic.csv')
fig,ax=plt.subplots(figsize=(8,3),layout='constrained')
for i,key in enumerate(['above','beetles','flies','moths']):
 a=r[r.axis==key];v=a[a['mode'].str.startswith('omit')].partial.values
 ax.scatter(v*100,i+np.linspace(-.13,.13,len(v)),s=12,color='#a9b6c4',label='Omit one species' if i==0 else None)
 for k,col,marker,l in [('base','#be582d','o','Full subset'),('family','#265d87','D','Family adjusted'),('animal','#138076','s','Zero plant share')]:
  x=a[a['mode']==k].partial
  if len(x):ax.scatter(x*100,i,s=55,color=col,marker=marker,label=l if i==1 else None)
ax.set(yticks=range(4),yticklabels=['Above canopy','Beetles','Flies','Moths'],ylim=(3.5,-.5),xlabel='Partial contribution of calls (%)')
ax.legend(ncol=2,frameon=False,bbox_to_anchor=(.5,1),loc='lower center');ax.grid(axis='x',alpha=.2)
save('Fig3')
