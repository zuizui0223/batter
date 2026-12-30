import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','font.family':'DejaVu Sans'})
fig,ax=plt.subplots(1,3,figsize=(13.5,4.5))
fig.subplots_adjust(top=.77,wspace=.38,left=.06,right=.98,bottom=.25)
fig.text(.06,.92,'When does longer sonar reach help?',size=17,weight='bold')
a,b,c=ax;z=pd.read_csv('species.csv');t=pd.read_csv('probability.csv');blue='#146E76';orange='#D76A32';grey='#647488'
a.scatter(z.stems.rank(pct=True)*100,z.freq,c=grey,s=9,alpha=.35,linewidth=0)
a.plot([12.5,37.5,62.5,87.5],z.groupby(pd.qcut(z.stems,4,labels=False)).freq.mean(),'o-',c=blue,lw=2.2)
a.set(xlabel='Range stem density percentile',ylabel='Peak frequency (kHz)')
a.set_title('A   Observed across 369 species',loc='left',weight='bold',size=11)
for axx,series in [(b,[(0,100,'Open',blue),(0,6,'6 m limit',orange),(0,3,'3 m limit',grey)]),(c,[(0,100,'Equal echo',blue),(6,100,'6 dB loss',orange),(12,100,'12 dB loss',grey)])]:
 for loss,cap,label,color in series:
  d=t[(t.loss==loss)&(t.cap==cap)]
  axx.plot(d.mu,100*d['median'],label=label,lw=2.3,c=color)
 axx.set(xscale='log',ylim=(-4,36),xlabel='Expected encounters at 50 kHz in open air',ylabel='Detection gain (percentage points)')
 axx.legend(frameon=False,loc='upper left',fontsize=9)
b.set_title('B   Modeled space limit',loc='left',weight='bold',size=11)
c.set_title('C   Modeled echo penalty',loc='left',weight='bold',size=11)
fig.text(.06,.06,'A shows unadjusted quartile means. B and C show median change in the chance of at least one detection for 25 vs 50 kHz across 13,982 cells.',size=9,color='#445165')
fig.savefig('gain.svg')
