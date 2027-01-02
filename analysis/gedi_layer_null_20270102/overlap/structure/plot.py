import pandas as pd,numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'font.size':10})
f,ax=plt.subplots(1,3,figsize=(12,4.4))
f.subplots_adjust(left=.07,right=.98,bottom=.22,top=.76,wspace=.38)
f.text(.05,.9,'Vertical separation and the distribution of acoustic diversity',weight='bold',size=16)
for i,(src,x,y,title,xl,yl) in enumerate([('network','pooled_sound','separation','A   Community diversity','Pooled acoustic Rao Q','Mean difference in upper use (pp)'),('tall','wd_density','separation','B   Spatial separation','Vegetation density contrast','Mean difference in upper use (pp)'),('tall','wd_density','excess_sound','C   Acoustic sorting','Vegetation density contrast','Between-layer Q above null (pp)')]):
 g=pd.read_csv('all'+src+'.csv')
 a=ax[i];a.set_title(title,loc='left',weight='bold',pad=11)
 if i==2:a.axhline(0,color='grey',lw=.8,ls=':')
 a.scatter(g[x],100*g[y],c='#316087' if not i else np.where(g[x]<g[x].median(),'#027d70','#c75b32'),s=39,edgecolors='white',linewidth=.6)
 a.set(xlabel=xl,ylabel=yl);a.text(.03 if i!=2 else .49,.94,'ρ = %.2f   n = %d'%(g[x].corr(g[y],method='spearman'),len(g)),transform=a.transAxes)
 a.margins(y=.19)
f.text(.07,.045,'B–C   Teal and orange denote the lower and upper halves of vegetation contrast among 16 survey groups.   pp = percentage points.',size=9)
f.savefig('Forest.pdf',metadata={'CreationDate':None})
