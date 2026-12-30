import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt,numpy as np,pandas as pd
mpl.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'bat2','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
b=pd.read_csv('blocks.csv');d=pd.read_csv('contrasts.csv')
fig,ax=plt.subplots(1,3,figsize=(14,4.5),layout='constrained')
for a,p,title,lim in zip(ax,['global','core'],['A   Global  ·  260 species','B   Forest subset  ·  46 species'],[7,36]):
 x=b[b.panel==p];labels=['Range dryness','Regional dryness','Within-region dryness','Tree openness','Regional RH deficit','Plant diet','Upper use']
 for i,c in enumerate(['#146b88','#b65329']):
  y=x[x.block==['sonar','wing'][i]];v=np.arange(len(y))
  a.barh(v+(i-.5)*.36,y.unique*100,.33,color=c,label=['Calls','Whole wing' if p=='global' else 'Digits'][i])
  for j,(_,r) in enumerate(y.iterrows()):
   if r.q_panel<.05:a.text(r['unique']*100+.01*lim,j+(i-.5)*.36,'*',va='center',weight='bold',fontsize=15)
 a.set(yticks=v,yticklabels=labels[:len(v)],xlim=(0,lim),xlabel='Unique contribution (%)')
 a.invert_yaxis();a.set_title(title,loc='left',weight='bold');a.legend(frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.5,-.14))
a=ax[2];a.axvline(0,c='.6',lw=1)
for i,(p,l,r) in enumerate([('global','eco','local'),('forest','eco','upper'),('core','eco','upper'),('core','humidity','upper')]):
 y=d[(d.panel==p)&(d.left==l)&(d.right==r)].iloc[0]
 a.plot([100*y.low,100*y.high],[i,i],color='#344054',lw=2);a.scatter(100*y.contrast,i,color='#344054')
a.set(yticks=range(4),yticklabels=['Regional – within\n260 · whole wing','Regional – upper\n58 · whole wing','Regional – upper\n46 · digits','RH deficit – upper\n46 · digits'],ylim=(3.6,-.6),xlabel='Change in gap (percentage points)')
a.set_title('C   Calls minus morphology',loc='left',weight='bold')
fig.savefig('Scale.svg',metadata={'Date':None})
