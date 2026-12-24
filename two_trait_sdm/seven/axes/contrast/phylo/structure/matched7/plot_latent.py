import pandas as pd,numpy as np,matplotlib.pyplot as plt
s=pd.read_csv('latent_summary.csv')
fig,axes=plt.subplots(1,3,figsize=(11.5,4.35))
fig.subplots_adjust(left=.115,right=.98,bottom=.25,top=.72,wspace=.28)
fig.text(.04,.9,'Vertical spacing after accounting for capture uncertainty',weight='bold',fontsize=16)
fig.text(.04,.80,'16 recurring species   /   10 landscapes   /   4,347 captures   /   posterior medians and 95% credible intervals',fontsize=10)
for ax,term,label in zip(axes,['spacing','cell_sd','PC1_by_density'],['A   Mean spacing change','B   Residual variation','C   PC1 × canopy density']):
 ax.set_title(label,weight='bold',fontsize=11,loc='left')
 for i,model in enumerate(['constant','free','full']):
  if term=='PC1_by_density' and model!='full':continue
  if term=='cell_sd' and model=='constant':continue
  h=s[(s.model==model)&(s.term==term)].sort_values('rho')
  v=h['median']
  ax.errorbar(v,np.arange(2,-1,-1)+(.16*(1-i) if term!='PC1_by_density' else 0),xerr=[v-h.lo,h.hi-v],fmt='o',capsize=3,ms=5,color=['#81858b','#bd5d26','#00766e'][i],label=['Common shifts only','Species × forest','Trait model'][i])
 ax.set(yticks=[0,1,2],ylim=(-.4,2.4),yticklabels=['ρ = 0.10','ρ = 0.02','Binomial'] if term=='spacing' else [],xlim=(0,.32 if term=='spacing' else 1.62))
 ax.spines[['top','right']].set_visible(False)
 ax.tick_params(labelsize=9)
axes[0].axvline(.2781074,ls=':',color='0.35')
axes[0].set_xlabel('Upper-share difference')
axes[1].set_xlabel('Species × forest SD (log odds)')
axes[2].set_xlabel('Log odds per SD × SD')
axes[0].legend(loc='upper left',bbox_to_anchor=(-.2,-.27),ncol=3,frameon=False,fontsize=9)
fig.text(.56,.06,'Dotted line in A marks the raw mean. Higher ρ allows more capture noise.',fontsize=8)
fig.savefig('latent.png',dpi=160);fig.savefig('preview.png',dpi=75)
