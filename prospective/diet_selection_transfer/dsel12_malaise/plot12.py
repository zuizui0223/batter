import pandas as pd
import matplotlib.pyplot as plt
d=pd.read_table('rounds.tsv').query("mode=='primary'").set_index('round')*1
fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4.5))
for k,sp,c in [('A','P. austriacus (BE, FL)','#aa461b'),('B','P. auritus (NP)','#006d76')]:
 for v,style in [('diet','o-'),('trap','s--')]:
  ax.plot(d.index,d[k+'_'+v]*100,style,color=c,label=sp if v=='diet' else None)
ax.set(ylim=(0,100),ylabel='Lepidoptera share of detections (%)',title='A   Guano (solid) and traps (dashed)')
ax.legend(loc='upper left',ncol=2,fontsize=8,frameon=False)
bx.bar(d.index,d.delta_gap*100,color='#355d79',width=.58)
bx.axhline(d.delta_gap.mean()*100,ls='--',color='#b54c1d')
bx.set(title='B   Difference between guano–trap gaps',ylabel='BE / FL average minus NP (percentage points)',ylim=(0,47))
for x,y in (d.delta_gap*100).items():bx.text(x,y+.8,f'{y:.1f}',ha='center')
for a in (ax,bx):
 a.set_xticks(d.index)
 a.set_xlabel('Sampling round')
 a.spines[['right','top']].set_visible(False)
fig.tight_layout()
fig.savefig('DSEL12.png',dpi=180)
