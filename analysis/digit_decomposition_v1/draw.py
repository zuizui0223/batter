from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path(__file__).resolve().parent;C=pd.read_csv(O/'coefficients.csv');S=pd.read_csv(O/'summary.csv')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':180})
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.2),gridspec_kw={'width_ratios':[1.1,1]},constrained_layout=True)
h=C.query("sample=='phyllo' and source=='direct' and min_species==4 and model=='joint' and term in ['d3','d5']")
labels={'forest_cluster':'Forest-adjusted (41 spp.)','phylo_reml':'Phylogenetic (34 spp.)','within_genus':'Within-genus (23 spp.)'}
for j,m in enumerate(labels):
 for t,color,dy in [('d3','#167A76',.12),('d5','#AF6740',-.12)]:
  r=h[(h.method==m)&(h.term==t)].iloc[0];y=2-j+dy
  a.errorbar(r.beta_10pct,y,xerr=[[r.beta_10pct-r.lo],[r.hi-r.beta_10pct]],fmt='o',color=color,capsize=3,label={'d3':'Digit III','d5':'Digit V'}[t] if j==0 else None)
a.axvline(0,color='#777777',lw=1);a.set_yticks([2,1,0],list(labels.values()));a.set_xlabel('Change in relative rank per 10% longer digit');a.set_title('A. Opposite digit associations',loc='left',fontweight='bold');a.legend(frameon=False,loc='lower right');a.set_ylim(-.5,2.5)
h=S.query("sample=='phyllo' and source=='direct' and min_species==4 and holdout=='forest_genus'").set_index('model')
ms=['size','size_D3','size_D5','joint','ratio_only'];lab=['Size','Size + digit III','Size + digit V','Both digits + size','Digit III/V']
v=h.loc[ms,'mse'].values;y=np.arange(len(ms))
b.barh(y,v,color=['#B7B7B7','#9BACA8','#B5A59C','#809198','#167A76']);b.set_yticks(y,lab);b.invert_yaxis();b.set_xlabel('Held-forest rank MSE (lower is better)');b.set_title('B. Unseen-genus prediction',loc='left',fontweight='bold');b.set_xlim(0,max(v)*1.24)
for i,x in enumerate(v):b.text(x+.002,i,f'{x:.3f}',va='center',fontsize=9)
fig.savefig(O/'digit_decomposition.png',dpi=220,bbox_inches='tight')
