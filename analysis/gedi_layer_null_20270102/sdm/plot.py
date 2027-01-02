import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
r=pd.read_csv('folds.csv').query("model=='integrated'")
h=pd.read_csv('summary.csv')
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#192b42','axes.labelcolor':'#192b42','axes.edgecolor':'#98a5b3'})
cols=['#007d74','#d67033','#475687']
with PdfPages('BatForestSDM.pdf') as pdf:
 fig,ax=plt.subplots(2,2,figsize=(11.7,8.3))
 fig.subplots_adjust(left=.09,right=.95,bottom=.16,top=.81,hspace=.62,wspace=.31)
 fig.text(.055,.92,'How much vertical structure transfers to a new forest?',size=19,weight='bold')
 fig.text(.055,.864,'15 held-out forest groups   /   17 surveys   /   72 species     •     Rao Q contrast = upper layer − lower layer',size=11)
 for k,l in enumerate(['sensory','motor']):
  a=ax[0,k];a.set_title(['A   Sensory diversity','B   Flight morphology diversity'][k],loc='left',fontweight='bold')
  low,hi=(-.54,.65) if k==0 else (-.84,.84)
  a.plot([low,hi],[low,hi],color='#9da9bb',ls='--');a.axhline(0,c='#c2cbd3',lw=.6);a.axvline(0,c='#c2cbd3',lw=.6)
  for j,(pol,name) in enumerate([('known','Local list supplied'),('sdm','Climate + range')]):
   d=r.query('pool==@pol and fd==@l')
   a.scatter(d.truth,d.estimate,color=cols[j],label=name,s=26,alpha=.82,edgecolor='white',lw=.4)
  a.set(xlim=(low,hi),ylim=(low,hi),xlabel='Observed contrast',ylabel='Predicted contrast')
  a.legend(frameon=False,fontsize=8,loc='upper left')
 a=ax[1,0];a.set_title('C   Absolute error in the FD contrast',loc='left',fontweight='bold')
 for k,l in enumerate(['sensory','motor']):
  vals=[h.query("model=='integrated' and pool==@p and fd==@l").fd_mae.iloc[0] for p in ['known','shared','regional','sdm']]
  a.bar(np.arange(4)+.18*(k-.5)*2,vals,.33,color=cols[k*2],label=l.title())
 a.set_xticks(range(4),['Local list','Shared only','Regional','Climate']);a.set_ylabel('Forest mean absolute error');a.legend(frameon=False,fontsize=8)
 a=ax[1,1];a.set_title('D   Correctly oriented FD reversals',loc='left',fontweight='bold')
 for j,(name,tot,yes) in enumerate([('Sensory · full list',38,34),('Motor · full list',42,39),('Sensory · shared',12,0),('Motor · shared',9,0)]):
  a.barh(3-j,1,color='#e4eaf0',height=.57);a.barh(3-j,yes/tot,color=cols[2*(j%2)],height=.57);a.text(1.03,3-j,f'{yes}/{tot}',va='center')
 a.set_yticks(range(4),['Motor · shared','Sensory · shared','Motor · full list','Sensory · full list']);a.set(xlim=(0,1.25),xticks=[0,.5,1],xticklabels=['0%','50%','100%'])
 fig.text(.06,.065,'A–C   One group held out. Shared only uses the overlap of observed species and climate candidates as a diagnostic.',size=9)
 fig.text(.06,.036,'D   Two groups held out together. Full lists are observed. Shared restricts both lists to ≥5 species in common. Pair comparisons overlap.',size=9)
 pdf.savefig(fig);plt.close(fig)
 fig,ax=plt.subplots(1,2,figsize=(11.7,8.3));fig.subplots_adjust(left=.23,right=.96,bottom=.15,top=.79,wspace=.12)
 fig.text(.055,.92,'Forest-level predictions for upper and lower layers',size=18,weight='bold')
 fig.text(.055,.87,'Positive values indicate higher functional diversity in the upper layer. Each row is a held-out survey.',size=11)
 for k,l in enumerate(['sensory','motor']):
  a=ax[k];a.set_title(l.title()+' FD contrast',fontweight='bold')
  v=r.query('fd==@l').pivot(index=['forest','method'],columns='pool',values=['truth','estimate'])
  y=np.arange(len(v));a.axvline(0,c='#72859b',lw=.8)
  for j,(x,n,c) in enumerate([(v.truth.known,'Observed','#142337'),(v.estimate.known,'Local list',cols[0]),(v.estimate.sdm,'Climate + range',cols[1])]):
   a.scatter(x,y+(j-1)*.22,c=c,s=24,label=n,zorder=4)
  a.set_yticks(y,[f.replace('_',' ')+' · '+('net' if m=='capture' else 'audio') for f,m in v.index] if k==0 else ['']*len(v));a.invert_yaxis();a.grid(axis='y',color='#e4eaf0');a.set_xlabel('Δ Rao Q')
 ax[0].legend(loc='upper left',bbox_to_anchor=(-.05,-.105),ncol=3,frameon=False)
 pdf.savefig(fig);plt.close(fig)
print(r.groupby('fd')[['truth','estimate']].agg(['min','max']))
