from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
H=Path(__file__).resolve().parent
r=pd.read_csv(H/'scenarios.csv');a=pd.read_csv(H/'radii.csv');l=pd.read_csv(H/'log_rate.csv')
fig,ax=plt.subplots(1,3,figsize=(14,4.4),layout='constrained')
ax[0].plot(a.khz,a.radius_open_m,'o-',label='Open',color='#167d8d')
ax[0].plot(a.khz,a.radius_closed_anchor_m,'o--',label='Closed, anchor',color='#825b3d')
ax[0].plot(a.khz,a.radius_closed_stress_m,'o:',label='Closed, stress',color='#825b3d')
ax[0].set(xlabel='Peak frequency (kHz)',ylabel='Modelled detection radius (m)',title='A  One-way propagation')
ax[0].legend(frameon=False,fontsize=9)
for name,co,label in [('tipping_empirical','#167d8d','Empirical taper'),('tipping_constant','#825b3d','Constant excess loss')]:
 u=r[r.scenario==name];ax[1].plot(u.ratio25,u.b,color=co,label=label);ax[1].fill_between(u.ratio25,u.lo,u.hi,color=co,alpha=.12)
ax[1].set(xlabel='Open / closed radius at 25 kHz',ylabel='Low-peak coefficient (rank scale)',title='B  Rank-based association')
ax[1].axhline(0,color='#777777',linewidth=.8);ax[1].axvline(1.12,color='#aaaaaa',ls='--');ax[1].legend(frameon=False,fontsize=9)
for kind,co,label in [('empirical','#167d8d','Empirical taper'),('physical','#825b3d','Constant excess loss')]:
 u=l[(l.kind==kind)&(l.dimension==3)&(l.pseudocount==.5)]
 ax[2].plot(u.ratio25,u.b,'o-',color=co,label=label);ax[2].fill_between(u.ratio25,u.lo,u.hi,color=co,alpha=.12)
ax[2].set(xlabel='Open / closed radius at 25 kHz',ylabel='Low-peak coefficient (log-rate scale)',title='C  Unranked activity contrast',xscale='log',xticks=[1,1.5,2,3,6,10],xticklabels=['1','1.5','2','3','6','10'])
ax[2].axhline(0,color='#777777',linewidth=.8);ax[2].axvline(1.12,color='#aaaaaa',ls='--')
for a0 in ax:a0.spines[['top','right']].set_visible(False);a0.grid(axis='y',alpha=.15)
fig.suptitle('Detection bias sensitivity: three European forest datasets',fontsize=15,fontweight='bold')
fig.savefig(H/'attenuation.png',dpi=140)
