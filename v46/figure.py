from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import pandas as pd,numpy as np
p=Path(__file__).resolve().parent
a=pd.read_csv(p/'curves.csv');b=pd.read_csv(p/'bins.csv');s=pd.read_csv(p/'sensitivity.csv')
mpl.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'v46','font.family':'DejaVu Sans','font.size':10,'text.color':'#19354a','axes.labelcolor':'#19354a','xtick.color':'#19354a','ytick.color':'#19354a'})
fig,(ax,ax2)=plt.subplots(1,2,figsize=(11.5,4.7),gridspec_kw={'width_ratios':[1.65,1]})
fig.subplots_adjust(left=.074,right=.97,bottom=.21,top=.79,wspace=.4)
fig.text(.03,.91,'Wing digit-ratio differences and vertical rank stability',size=17,weight='bold')
for obj in [ax,ax2]:
 obj.spines[['top','right','left']].set_visible(False)
 obj.spines['bottom'].set_color('#afbdc9')
 obj.grid(axis='y',color='#e4eaef')
 obj.set_axisbelow(True)
 obj.tick_params(length=0,pad=6)
ax.set_title('A   Agreement across forests',loc='left',weight='bold',pad=10)
ax.plot(a.delta,a.logistic,color='#007b79',lw=2.5,label='Logistic')
ax.plot(a.delta,a.step,color='#c65b23',drawstyle='steps-post',lw=2,ls='--',label='Step')
ax.plot(a.delta,a.S10,color='#7653a2',lw=1.8,label='Smooth S (width 0.10)')
ax.scatter(b.x,b.rate,s=20+b.n,color='#19354a',zorder=4,edgecolor='white')
for row in b.itertuples():ax.annotate(str(row.n),(row.x,row.rate),xytext=(0,8),textcoords='offset points',ha='center',size=9,bbox=dict(facecolor='white',edgecolor='none',pad=.35,alpha=.9))
ax.set(xlim=(0,.716),ylim=(.50,1.084),xlabel='Absolute difference in digit III / digit V')
ax.yaxis.set_major_formatter(PercentFormatter(1))
ax.legend(frameon=False,loc='lower right',fontsize=9)
ax2.set_title('B   Estimated cut point',loc='left',weight='bold',pad=10)
labels=['All pairs','Omit Amana','Omit Paracou','≥ 3 forests','≥ 4 forests','≥ 10 captures']
cuts=[s.cut.iloc[2],s[s.key=='Amana'].cut.iloc[0],s[s.key=='Paracou'].cut.iloc[0],*s.cut.iloc[6:9]]
ax2.axvline(cuts[0],ls='--',color='#c65b23',alpha=.65)
ax2.scatter(cuts,range(6),color='#c65b23',s=45,zorder=3)
for i,v in enumerate(cuts):ax2.text(v+.009,i,f'{v:.3f}',va='center')
ax2.set(yticks=range(6),yticklabels=labels,xlim=(0,.204),ylim=(5.5,-.5),xlabel='Best step location')
fig.text(.03,.035,'Points show bin means with numbers of species pairs. Curves use all 266 pairs. Cut points were re-estimated for each subset.',size=9)
fig.savefig(p/'shape.svg',metadata={'Date':None})
fig.savefig('/tmp/shape.png',dpi=90)
