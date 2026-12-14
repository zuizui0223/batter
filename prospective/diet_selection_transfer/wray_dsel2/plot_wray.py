"""Plot the original frozen DSEL2 means: python plot_wray.py OUTPUT_DIRECTORY."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p=Path(sys.argv[1])
s=pd.read_csv(p/'summary_scores.tsv',sep='\t')
s=s[(s.cohort=='treatment_only')&(s.measurement=='reads')&(s.epsilon==.02)]
models=['A','D','H','C','M','S']
labels=['Local\ntraps','Training\ndiet','Hellinger\ndiet mean','Seasonal\ndiet','Equal\nmix','Ratio\ncorrection']
colors=['#9ba4ae','#2269ad','#258c87','#72b6a2','#8da5cc','#d47534']
fig,axes=plt.subplots(2,2,figsize=(12,7.8),sharey=True)
for row,sp in enumerate(['EPFU','MYLU']):
    for col,split in enumerate(['leave_site_out','forward_2015_2016_to_2017_2018']):
        ax=axes[row,col]
        g=s[(s.species==sp)&(s.split==split)].set_index('model')
        vals=g.loc[models,'H2'].values
        ax.bar(np.arange(6),vals,color=colors,width=.72)
        for k,v in enumerate(vals):
            ax.text(k,v+.009,f'{v:.3f}',ha='center',va='bottom',fontsize=9)
        ax.set_xticks(np.arange(6),labels,fontsize=9)
        ax.set_ylim(0,.50)
        ax.grid(axis='y',alpha=.18)
        ax.set_axisbelow(True)
        for edge in ['top','right']:
            ax.spines[edge].set_visible(False)
        name='Eptesicus fuscus' if sp=='EPFU' else 'Myotis lucifugus'
        splitname='Whole-site holdout' if col==0 else 'Train 2015–16 → test 2017–18'
        ax.set_title(f'{name} | {splitname}\n{int(g.n_held_sites.iloc[0])} evaluated sites, {int(g.n_test_contexts.iloc[0])} site-year-weeks',fontsize=10.5,loc='left',pad=11)
        if col==0:
            ax.set_ylabel('Squared Hellinger loss (lower is better)')
fig.suptitle('Predicting recorded bat diet in Wisconsin',fontsize=18,x=.08,ha='left',y=.99)
fig.text(.08,.94,'Nine matched insect orders · relative DNA reads · equal site weights · original frozen analysis',fontsize=11,color='#555555')
fig.text(.08,.025,'Bars are mean site losses, not confidence intervals. Species share one study campaign.\nDiet/trap correction can include molecular and sampling biases; these results do not identify causal preference.',fontsize=9,color='#444444')
fig.subplots_adjust(top=.86,bottom=.15,left=.08,right=.985,wspace=.16,hspace=.52)
fig.savefig(p/'batter_dsel2_prediction_comparison.png',dpi=190,facecolor='white')
fig.savefig(p/'batter_dsel2_prediction_comparison.svg',facecolor='white')
plt.close(fig)
