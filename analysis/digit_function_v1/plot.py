import numpy as np,pandas as pd,matplotlib.pyplot as plt
w=pd.read_csv('panel.csv').dropna(subset='capture')
fig,ax=plt.subplots(1,3,figsize=(12,4))
fig.subplots_adjust(left=.07,bottom=.23,right=.98,wspace=.3,top=.75)
for a,x,label in zip(ax,['III','V','ratio'],['Digit III','Digit V','Digit III / V']):
 X=np.c_[np.ones(len(w)),w.mass,w.FA,w.voice_low]
 def adj(v):return v-X@np.linalg.lstsq(X,v,rcond=None)[0]
 y=adj(w.capture);v=adj(w[x]);p=np.polyfit(v,y,1)
 a.axhline(0,color='#ccd4df',lw=.8)
 a.scatter(v,y,color=np.where(w.family=='Phyllostomidae','#146e76','#cc723e'),s=30)
 a.plot(np.sort(v),np.polyval(p,np.sort(v)),color='#142a42')
 a.set_title(label,loc='left',weight='bold');a.spines[['top','right']].set_visible(False)
 a.set_xlabel('Adjusted log trait')
ax[0].set_ylabel('Adjusted upper capture share')
fig.text(.07,.9,'Upper forest use across 34 bat species',weight='bold',size=15)
fig.text(.07,.042,'Separate OLS partial plots adjusted for mass, forearm length and peak frequency. Teal indicates Phyllostomidae. See tables for phylogenetic tests.',size=9)
fig.savefig('digits.svg')
