from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent/'outputs'
d=pd.read_csv(P/'joint_niche_variance.csv')
d=d.query("scenario=='matched_primary' and method=='raw'")
f=pd.read_csv(P/'pairwise.csv').query("cohort=='matched_primary' and method=='mass_adjusted' and trait in ['digit3_mm','digit5_mm']")
z=pd.read_csv(P/'documented_food_pairs_dedup.csv.gz')
fig,ax=plt.subplots(1,3,figsize=(14,4.9),layout='constrained')
traits=['mass','digits','geometry','peak','voice'];labs=['Mass','DIII + DV','AR + WL','Peak frequency','Voice (3 traits)']
for i,t in enumerate(traits):
 q=d[d.trait_set.eq(t)].set_index('domain')
 ax[0].barh(i-.16,100*q.loc['climate_all','partial_r2'],.29,color='#4477AA',label='Climate' if i==0 else None)
 ax[0].barh(i+.16,100*q.loc['diet_composition','partial_r2'],.29,color='#D99035',label='Coarse diet' if i==0 else None)
 labs[i]+=' (n='+str(int(q.iloc[0].n))+')'
ax[0].set_yticks(range(len(labs)),labs);ax[0].invert_yaxis();ax[0].set_xlabel('Residual variation explained (%)');ax[0].set_title('A  Matched niche domains');ax[0].legend(frameon=False,loc='center right');ax[0].set_xlim(0,45)
cols=['bio1_q50','bio4_q50','bio12_q50','bio15_q50','diet_invertebrate_pct','diet_fruit_pct','diet_effective_categories'];names=['Temperature','Temp. seasonality','Precipitation','Prec. seasonality','Invertebrate %','Fruit %','Diet categories']
for t,off,c,name in [('digit3_mm',-.13,'#007D76','DIII'),('digit5_mm',.13,'#A04D85','DV')]:
 arr=f[f.trait.eq(t)].set_index('niche').rho.loc[cols];ax[1].scatter(arr,np.arange(len(cols))+off,c=c,label=name,s=45,zorder=3)
ax[1].axvline(0,color='0.5',lw=.8);ax[1].set_yticks(range(len(cols)),names);ax[1].invert_yaxis();ax[1].set_xlabel('Partial rank correlation (mass-controlled)');ax[1].set_xlim(-.42,.42);ax[1].set_title('B  Digit contrasts (n=152)');ax[1].legend(frameon=False)
ax[2].scatter(z.broad_diet_hellinger,z.jaccard_distance,s=12,alpha=.25,color='#3D7779',edgecolors='none');ax[2].axhline(.5,ls='--',lw=.8,color='0.4');ax[2].set(xlabel='Coarse diet Hellinger distance',ylabel='Recorded plant label Jaccard distance',xlim=(-.04,1.04),ylim=(-.04,1.04),title='C  Coarse diet misses item differences')
ax[2].text(.05,.06,'299 dependent pairs; 81 study-name groups',transform=ax[2].transAxes,fontsize=8)
for a in ax:
 a.spines[['top','right']].set_visible(False);a.tick_params(labelsize=9)
fig.savefig(P/'macro_patterns.png',dpi=160,bbox_inches='tight')
