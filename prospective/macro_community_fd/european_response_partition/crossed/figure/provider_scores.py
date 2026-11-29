"""Provider-specific test performance with joint provider and block exclusion."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
df=pd.read_csv(HERE.parent/'predict/joint_provider_scores.csv')
df=df.query("match=='provider_year_pair' and roster=='fixed'").sort_values('provider_index')
assert len(df)==6 and np.all(df['shared_minus_no_R50']>0)
labels=[f'Dataset {i+1}' for i in df.provider_index]+['Equal-dataset mean']
fig,axes=plt.subplots(1,2,figsize=(8.7,4.85),sharey=True)
fig.subplots_adjust(left=.21,right=.97,bottom=.25,top=.76,wspace=.15)
fig.text(.055,.929,'Does forest structure help predict a held-out dataset?',size=17,
         fontweight='bold',color='#172F36')
fig.text(.055,.865,'Ten bat species matched across regions by dataset, year and species pair.',size=10,color='#435A61')
for ax,col,title,color in zip(axes,['shared_minus_no_R50','regional_minus_shared'],
        ['Add a shared R50 response','Allow that response to differ by region'],['#197377','#A45531']):
    vals=list(df[col])+[df[col].mean()]
    ax.axvline(0,color='#69767B',lw=1.15)
    for i,x in enumerate(vals):
        if i==6:ax.axhspan(5.5,6.5,color='#E9F0F0')
        ax.plot([0,x],[i,i],color=color,lw=1.25)
        ax.scatter(x,i,s=43 if i<6 else 60,color=color,marker='o' if i<6 else 'D',zorder=3)
    ax.set_title(title,loc='left',fontsize=10.0,pad=13,fontweight='bold')
    ax.set_xlim(-.0069,.0076);ax.set_ylim(6.55,-.6)
    ax.set_xticks([-.005,0,.005]);ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:'0' if x==0 else f'{x:+.3f}'))
    ax.set_yticks(range(7),labels)
    ax.tick_params(axis='both',length=0,labelsize=9)
    ax.grid(axis='x',color='#DFE6E5',linewidth=.55);ax.set_axisbelow(True)
    for sp in ax.spines.values():sp.set_visible(False)
fig.text(.53,.146,'Change in test log score (nats per comparison)',ha='center',size=10)
fig.text(.055,.058,'Each test excludes its dataset and 200-km block from training in both regions. Positive values indicate better prediction.',size=8.2,color='#41545B')
fig.savefig(HERE/'provider_scores.png',dpi=210,facecolor='white')
