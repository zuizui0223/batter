import pandas as pd,numpy as np,matplotlib.pyplot as plt
a=pd.read_csv('acoustic_models.csv').query("scenario=='main' and case=='main'")
v=pd.read_csv('acoustic_prediction.csv').query("score=='all'").pivot(index='model',columns='case',values='mae')
fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4))
fig.subplots_adjust(left=.16,right=.97,bottom=.26,top=.71,wspace=.45)
fig.text(.04,.9,'Acoustic traits and upper-canopy density',fontsize=17,weight='bold')
fig.text(.04,.81,'10 landscapes   /   16 recurring species   /   45 held-out forest pairs',fontsize=11)
names=['Bandwidth','Peak frequency','Duration']
keys=['log_band','log_pf','log_dur']
for j,(c,l) in enumerate(zip(['#04736a','#a54623'],['Separate','Joint'])):
 h=a[a.model=='joint'] if j else a[a.model==a.trait]
 h=h.set_index('trait').loc[keys]
 ax.errorbar(h.beta,np.array([2,1,0])+.1-j*.2,xerr=h.hi-h.beta,fmt='o',label=l,color=c,capsize=3)
ax.axvline(0,color='0.5',ls=':')
ax.set(yticks=[2,1,0],yticklabels=names,ylim=(-.45,2.45),xlabel='Interaction on log-odds scale')
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.22),ncol=2,frameon=False)
ax.set_title('A   Estimates and 95% intervals',weight='bold',fontsize=11,loc='left')
for j,(k,c) in enumerate(zip(['density','adjusted'],['#31587c','#945789'])):
 bx.scatter(v.loc[keys+['pc','joint'],k],np.arange(5)[::-1],color=c,label=['Density','Density + trough'][j])
bx.axvline(.2949482311677405,color='0.35',ls=':')
bx.set(yticks=np.arange(5)[::-1],yticklabels=names+['PC1','All three'],ylim=(-.5,4.5),xlabel='Mean absolute error')
bx.set_title('B   Prediction of spacing changes',weight='bold',fontsize=11,loc='left')
bx.legend(loc='upper center',bbox_to_anchor=(.5,-.22),ncol=2,frameon=False)
for z in (ax,bx):
 z.spines[['top','right']].set_visible(False);z.tick_params(labelsize=9)
fig.text(.04,.02,'The dotted line in B marks no change in signed species differences. Smaller errors indicate better prediction.',fontsize=9)
fig.savefig('acoustic.png',dpi=160);fig.savefig('preview_a.png',dpi=75)
