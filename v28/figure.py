"""Show focal matches and paired changes in squared error by forest."""
import sys
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd

out=Path(__file__).resolve().parent
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none',
    'svg.hashsalt':'BatVerticalDB28','axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':'#B3C4CA','text.color':'#143C49',
    'axes.labelcolor':'#143C49','xtick.color':'#385765','ytick.color':'#385765'})
a=pd.read_csv(out/'byforest.csv').query("min_n==5 and subset=='all' and outcome=='absolute'").set_index('forest')
s=pd.read_csv(out/'gap_predictions.csv').query("cutoff==5")
s['diff']=(s.actual-s['mean'])**2-(s.actual-s.linear)**2
v=s.groupby(['forest','panel'])['diff'].mean().groupby(level=0).mean()
size=s.groupby('forest').size()
order=list(a.sort_values('far_minus_near',ascending=False).index)+sorted(set(v.index)-set(a.index))
fig,(l,r)=plt.subplots(1,2,figsize=(12,6.85),gridspec_kw={'width_ratios':[1,1.1]})
fig.subplots_adjust(left=.177,right=.935,top=.764,bottom=.225,wspace=.26)
navy='#3A6490'
teal='#00786A'
orange='#B44E25'
fig.text(.032,.918,'Digit proportions and differences in upper-stratum captures',fontsize=17,weight='bold')
fig.text(.032,.859,'Each row is one forest. The digit ratio is the mean length of digit III divided by that of digit V.',fontsize=11)
l.set_title('A   Same focal species, different partners',fontsize=11,loc='left',weight='bold',pad=19)
r.set_title('B   Predicting the gap in held-out forests',fontsize=11,loc='left',weight='bold',pad=19)
l.set(yticks=range(14),yticklabels=[s.replace('_',' ') for s in order],xlim=(0,62),xticks=range(0,61,10),
      xlabel='Mean absolute difference (percentage points)')
r.set(yticks=[],xlabel='Reduction in squared error (points²)')
r.axvline(0,color='#94A7AC',lw=1)
for ax in [l,r]:
    ax.set_ylim(13.65,-.65)
    ax.tick_params(axis='y',length=0)
    ax.axhline(10.5,c='#C3D4D9',lw=1,ls='--')
    for y in range(0,14,2):
        ax.axhspan(y-.46,y+.46,facecolor='#F3F7F8',zorder=-5)
for i,site in enumerate(order):
    if site in a.index:
        p,q=a.loc[site,['near','far']]
        l.plot([p,q],[i,i],lw=2.5,c='#A1B1B8')
        l.scatter([p],[i],s=42,c=navy,zorder=3)
        l.scatter([q],[i],s=43,c=teal,marker='D',zorder=3)
    else:
        l.text(30,i,'No matched contrast',color='#617984',va='center',ha='center',fontsize=9)
    value=v[site]
    r.barh(i,value,height=.52,color=teal if value>0 else orange)
    r.text(1.025,i,str(size[site]),transform=r.get_yaxis_transform(),fontsize=9,va='center',ha='right')
r.text(1.025,1.02,'n',transform=r.transAxes,ha='right',size=9)
l.scatter([],[],s=35,color=navy,label='Ratio difference ≤5%')
l.scatter([],[],s=38,color=teal,marker='D',label='Difference >5%')
l.legend(loc='upper center',bbox_to_anchor=(.5,-.139),frameon=False,fontsize=9,ncol=2)
fig.text(.035,.069,'A   Partners are on the same side of the focal ratio within one sampling panel. Larger gaps occurred in 10 of 11 forests.',size=9.5)
fig.text(.035,.029,'B   Positive values favour digit-ratio distance over the training mean. Each fit omits the focal forest and both genera. n counts pair comparisons.',size=9.5)
fig.savefig(out/'gap.svg',metadata={'Date':None})
p=out/'gap.svg'
p.write_text('\n'.join(line.rstrip() for line in p.read_text().splitlines())+'\n')
if '--preview' in sys.argv:fig.savefig('/tmp/batter27.png',dpi=99)
