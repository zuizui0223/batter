import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
z=pd.read_csv('species.csv');Q=pd.qcut(z.annual_rain_sqrt,4,labels=False)
fig,axes=plt.subplots(1,2,figsize=(10,4.5))
for ax,y,title,unit in zip(axes,[z.frequency_kHz,z.advantage_m],['A   Observed peak frequency','B   Extra reach at 25 vs 50 kHz'],['Peak frequency (kHz)','Predicted distance difference (m)']):
 rng=np.random.default_rng(47)
 for i,c in enumerate(['#B96023','#B47A44','#428C8F','#116479']):
  v=y[Q==i];m=v.mean()
  ax.scatter(i+rng.uniform(-.24,.24,len(v)),v,s=10,c=c,alpha=.48,linewidths=0)
  ax.plot([i-.26,i+.26],[m,m],color='#17273A',lw=2.4)
  ax.text(i+.28,m,f'{m:.2f}' if unit.endswith('(m)') else f'{m:.1f}',fontsize=9,ha='left',va='center',weight='bold')
 ax.set_xticks(range(4),['Driest','Q2','Q3','Wettest']);ax.set_xlim(-.45,3.8)
 ax.set_title(title,loc='left',weight='bold',fontsize=13,pad=12);ax.set_ylabel(unit)
 ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
fig.subplots_adjust(bottom=.25,left=.08,right=.985,top=.88,wspace=.28)
fig.text(.08,.09,'Range precipitation quartiles  /  369 species  /  bars show unadjusted species means',fontsize=10)
fig.text(.08,.038,'ERA5 sampled nights at or above 10 °C. Panel B holds sonar budget constant at 50 dB.',fontsize=9)
fig.savefig('sonar.svg')
