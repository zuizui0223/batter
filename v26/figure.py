"""Render the species association and matched held-out gains."""
import sys
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from morph import T,out
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none',
    'svg.hashsalt':'BatVerticalDB26','axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#B3C4CA','text.color':'#163C4B','axes.labelcolor':'#163C4B',
    'xtick.color':'#385765','ytick.color':'#385765'})
fig,(a,b)=plt.subplots(1,2,figsize=(12.3,6.5))
fig.subplots_adjust(left=.084,right=.955,top=.753,bottom=.248,wspace=.55)
fig.text(.038,.917,'Wing proportions and upper-stratum capture ranks',fontsize=19,weight='bold')
fig.text(.038,.856,'34 species   /   397 species pairs   /   704 comparisons across 14 forests',fontsize=12)
teal='#047C74'
rust='#B35632'
t=T[['R','AR']].dropna()
a.set_title('A   Wing shape across species',loc='left',pad=18,weight='bold')
a.grid(color='#E5ECEF',axis='y',zorder=0)
a.scatter(t.R,t.AR,s=42,c=teal,edgecolors='white',linewidths=.7,alpha=.82,zorder=3)
a.set(xlim=(1.1,2.07),ylim=(4.7,10.28),xlabel='Third digit length / fifth digit length',ylabel='Wing aspect ratio')
for k,lab,dx,dy in [('molossus_rufus','M. rufus',-13,-4),('molossus_molossus','M. molossus',-13,-4),('peropteryx_kappleri','P. kappleri',-12,-3)]:
    a.annotate(lab,(t.R[k],t.AR[k]),xytext=(dx,dy),textcoords='offset points',ha='right',fontsize=9,style='italic')
m=pd.read_csv(out/'morphology.csv').query('trait=="AR" and adjust=="FL"').iloc[0]
a.text(.96,.08,f'Spearman ρ = {m.rho:.2f}',transform=a.transAxes,ha='right',weight='bold')
e=pd.read_csv(out/'sites.csv').query('case=="FL_AR" and penalty==1').sort_values('gain')
b.set_title('B   Gain from adding the digit ratio',loc='left',pad=18,weight='bold')
b.spines['left'].set_visible(False)
b.axvline(0,lw=1,color='#91A9B0')
b.set(ylim=(-.7,13.7),xlim=(-.37,.27),yticks=np.arange(14),
      yticklabels=[s.replace('_',' ')+'  ('+str(n)+')' for s,n in zip(e.forest,e.records)],
      xlabel='Change in mean log score')
b.tick_params(axis='y',length=0,labelsize=9)
for y,v in enumerate(e.gain):
    color=teal if v>0 else rust
    b.plot([0,v],[y,y],c=color,lw=1.9)
    b.scatter(v,y,c=color,s=33,zorder=3)
fig.text(.039,.122,'A   Each point is a species. The digit ratio uses species means. Forearm-adjusted rank correlation is '+f'{m.partial_rank:.2f}.',fontsize=10)
fig.text(.039,.074,'B   Baseline predictors are forearm length and aspect ratio. Training excludes the focal forest and both focal genera.',fontsize=10)
fig.text(.039,.033,'     Counts in parentheses are non-tied panel comparisons. Positive values indicate better predictions. Forest mean '+f'{e.gain.mean():+.3f}.',fontsize=10)
fig.savefig(out/'wing.svg',metadata={'Date':None})
svg=out/'wing.svg'
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
if __name__=='__main__' and '--preview' in sys.argv:
    fig.savefig('/tmp/batter26.png',dpi=95)
