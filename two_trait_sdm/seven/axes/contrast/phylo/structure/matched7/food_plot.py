import matplotlib.pyplot as plt
import pandas as pd
v=pd.read_csv('food_tests.csv').set_index(['scope','model'])
fig,axes=plt.subplots(1,3,figsize=(10.2,3.45),sharey=True)
for ax,(scope,ids,title) in zip(axes,[('10H',[-7,0,1,2],'Projected  /  4 forests'),('10H',[-7,0,10,5],'Inventory  /  same 4'),('10known',[-7,0,10,5],'Inventory  /  6 forests')]):
 d=v.loc[scope].loc[ids]
 for j,(metric,color,label) in enumerate([('direction','#007975','Gap direction'),('joint_hit','#da6735','Direction and both ranks')]):
  bars=ax.barh([3-i+.16-j*.32 for i in range(4)],d[metric]*100,.29,color=color,label=label)
  ax.bar_label(bars,fmt='%.1f',padding=3,fontsize=9)
 ax.set(yticks=[3,2,1,0],yticklabels=['Baseline','Food proxy','Co-occurrence','Both'],xlim=(0,119),xticks=[0,50,100])
 ax.set_title(title,fontsize=11,loc='left',weight='bold')
 ax.spines[:].set_visible(False)
 ax.tick_params(length=0,pad=5)
 ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True)
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',frameon=False,ncol=2)
fig.suptitle('Held-out forest pairs   /   weighted accuracy (%)',weight='bold',fontsize=14)
fig.tight_layout(rect=[0,.1,1,.98])
fig.savefig('food.png',dpi=150)
