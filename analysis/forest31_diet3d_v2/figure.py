"""Manuscript-style data figure. Example species chosen by external-diet gap, never observed use."""
from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
P=Path(__file__).resolve().parent;O=P/'outputs';B=P.parent/'forest31_macro_bridge_v1'
M=pd.read_csv(O/'matched_capture_rows.csv.gz').query("scope=='stature19' and panel=='presence_union_15km'")
F=pd.read_csv(B/'outputs/forest31_coverage.csv')[['forest','lat','lon']]
L=pd.read_csv(O/'diet_3d_primary_19species.csv.gz').query("bin_type=='absolute'").merge(F,on='forest',validate='many_to_one')
pair=pd.read_csv(O/'similar_climate_pairs.csv.gz').query("scope=='stature19' and panel=='presence_union_15km'")
f=M.groupby('forest').size().idxmax()
p=pair[pair.forest.eq(f)].copy();p['gap']=p.diet_gap.abs();r=p.sort_values(['gap','bat_a','bat_b'],ascending=[False,True,True]).iloc[0]
species=[r.bat_a,r.bat_b]
fig=plt.figure(figsize=(11,7.1),layout='constrained');gs=fig.add_gridspec(2,3,height_ratios=[1.05,1])
mx=L[L.bat_key.isin(species)].climate_layer_score.max();norm=Normalize(0,mx)
for j,b in enumerate(species):
 ax=fig.add_subplot(gs[0,j],projection='3d');q=L[L.bat_key.eq(b)].copy();z=(q.height_lo_m+q.height_hi_m)/2;z[q.height_hi_m.eq(np.inf)]=45.
 ax.scatter(q.lon,q.lat,z,c=q.climate_layer_score,norm=norm,cmap='viridis',s=15+210*q.climate_layer_score/mx,edgecolors='none',alpha=.9)
 ax.set(xlabel='Longitude (°)',ylabel='Latitude (°)',zlabel='Height (m)',title=b.replace('_',' ').capitalize(),zlim=(0,48));ax.set_zticks([0,10,20,30,40]);ax.view_init(25,-65);ax.tick_params(labelsize=7)
ax=fig.add_subplot(gs[0,2]);q=L[L.forest.eq(f)&L.bat_key.isin(species)]
for b,c in zip(species,['#4c78a8','#e08b42']):
 z=q[q.bat_key.eq(b)].sort_values('bin_id');ax.plot(z.climate_layer_score,np.arange(7),'-o',lw=1.8,label=b.replace('_',' ').capitalize(),color=c)
ax.set(yticks=np.arange(7),yticklabels=['0–5','5–10','10–15','15–20','20–30','30–40','40+'],xlabel='Climate × layer mass',ylabel='Height interval (m)',title=f'Columns at {f}');ax.legend(fontsize=7,loc='best',frameon=False);ax.grid(alpha=.17)
a=M[M.groupby('forest').forest.transform('size').gt(1)].copy();a['x']=a.external_diet-a.groupby('forest').external_diet.transform('mean');a['y']=a.upper_share-a.groupby('forest').upper_share.transform('mean');w=1/a.groupby('forest').forest.transform('size');beta=np.sum(w*a.x*a.y)/np.sum(w*a.x*a.x)
ax=fig.add_subplot(gs[1,:2]);ax.scatter(a.x,a.y,s=22,alpha=.65,color='#257c68',linewidth=0);x=np.linspace(a.x.min(),a.x.max(),100);ax.plot(x,beta*x,color='#143f39',lw=2,label=f'Forest-equal slope = {beta:.2f}');ax.axhline(0,color='0.75',lw=.7);ax.axvline(0,color='0.75',lw=.7);ax.set(xlabel='Predicted upper use, centered within forest',ylabel='Observed upper use, centered within forest',title='Resource niche separates species within forests');ax.legend(frameon=False,loc='upper left')
ax=fig.add_subplot(gs[1,2]);d=pd.read_csv(O/'contrast_only_held_forest_scores.csv').query("scope=='stature19' and model in ['traits_climate','traits_climate_diet']");s=d.pivot(index='panel',columns='model',values='forest_equal_mse').reindex(['presence_union_15km','presence_union_5km','named_counts']);y=np.arange(len(s))
ax.barh(y+.16,s.traits_climate,height=.29,color='#aeb7bc',label='Climate + traits');ax.barh(y-.16,s.traits_climate_diet,height=.29,color='#257c68',label='+ external diet');ax.set(yticks=y,yticklabels=['15 km','5 km','Stem counts'],xlabel='Held-forest contrast MSE',title='Relative use, not absolute height');ax.legend(fontsize=8,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.23),ncol=1);ax.invert_yaxis();ax.spines[['top','right']].set_visible(False)
fig.suptitle('Climate × documented food niche: forest-column 3D projection',fontsize=16,fontweight='bold')
# Joint color scale on 3D points; overflow visualized at 45 m, not a measured altitude.
fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='viridis'),ax=fig.axes[:2],location='bottom',shrink=.65,pad=.04,label='Horizontal climate score × absolute-layer mass')
fig.savefig(O/'figure_diet_3d.png',dpi=150)
pd.DataFrame([dict(forest=f,bat_a=r.bat_a,bat_b=r.bat_b,climate_gap=r.climate_gap,resource_gap=r.diet_gap,observed_gap=r.observed_gap,rule='largest predicted external-diet upper gap among comparable-climate pairs in forest with most observations; no observed outcome for selection')]).to_csv(O/'figure_example_selection.csv',index=False)
