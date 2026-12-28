from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
O=Path(__file__).resolve().parent
x=pd.read_csv(O/'trait_space.csv');p=pd.read_csv(O/'pca_loadings.csv',index_col=0)
colors={'aerial':'#117B91','fruit':'#DE8D27','animal_glean':'#607646','omnivore':'#8A72A8','nectar':'#D55E7A','flutter':'#6B7280','trawl':'#5B9FCD','blood':'#A64B35'}
labels={'aerial':'Aerial insectivore','fruit':'Frugivore','animal_glean':'Gleaner','omnivore':'Omnivore','nectar':'Nectarivore','flutter':'Flutter-detection','trawl':'Trawler','blood':'Sanguivore'}
fig,axs=plt.subplots(1,2,figsize=(10.2,4.7),sharex=True)
for ax,y in zip(axs,['PC2','PC3']):
 for g,h in x.groupby('guild'):
  ax.scatter(h.PC1,h[y],s=28,c=colors[g],edgecolor='white',linewidth=.45,alpha=.9,label=f"{labels[g]} (n={len(h)})")
 ax.axhline(0,c='#c0c5ca',lw=.7);ax.axvline(0,c='#c0c5ca',lw=.7)
 ax.set_xlabel(f"PC1 ({100*p.loc['PC1','explained_variance']:.1f}%)")
 ax.set_ylabel(f"{y} ({100*p.loc[y,'explained_variance']:.1f}%)")
 ax.spines[['right','top']].set_visible(False)
handles,lab=axs[0].get_legend_handles_labels()
fig.legend(handles,lab,loc='lower center',ncol=4,frameon=False,fontsize=8)
fig.suptitle('Functional trait space of 79 bats with directly measured traits',fontsize=13,x=.5,y=.98)
fig.text(.5,.855,'PC1: larger digit III/V, lower peak frequency, narrower bandwidth →',ha='center',fontsize=9,color='#475569')
fig.subplots_adjust(bottom=.24,top=.80,wspace=.29,left=.09,right=.98)
fig.savefig(O/'trait_space.png',dpi=160,facecolor='white')
