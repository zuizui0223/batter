import pandas as pd,numpy as np,matplotlib.pyplot as plt
from scipy.stats import rankdata
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10,'pdf.fonttype':42})
d=pd.read_csv('forest31.csv')
fig,axs=plt.subplots(2,2,figsize=(10,7))
fig.subplots_adjust(left=.10,right=.97,top=.87,bottom=.13,hspace=.62,wspace=.30)
fig.text(.06,.95,'Where does vertical separation emerge?',fontsize=18,weight='bold')
for ax,(title,x,y,c,cond) in zip(axs.flat,[
('A    Tree richness and effective layers','S','layers',['ha','dbh'],['layers']),
('B    Tree richness and profile variation','S','mosaic',['ha','dbh'],['layers']),
('C    Acoustic diversity and separation','sound_both','sep_both',['mic','n_both','age_both','wing_both'],[]),
('D    Profile variation and separation','mosaic','sep_both',['mic','n_both','age_both','wing_both','sound_both','layers'],[])]):
 g=d.dropna(subset=c+[x,y]+cond)
 z=rankdata(g[[x,y]+c],axis=0); X=np.column_stack((np.ones(len(g)),z[:,2:]))
 u,v=(z[:,:2]-X@np.linalg.lstsq(X,z[:,:2],rcond=None)[0]).T
 l=np.array([min(u),max(u)])
 ax.plot(l,l*(u@v)/(u@u),color='#47647d',lw=1.5)
 colors=np.where(g.scope.isin(['regional','woody']),'#ce5f24','#087b77') if x=='S' else '#345788'
 ax.scatter(u,v,s=45,c=colors,edgecolor='white',lw=.6,zorder=3)
 ax.set_title(title,loc='left',weight='bold',fontsize=11,pad=9)
 ax.set_xlabel(dict(S='Inventory richness',sound_both='Acoustic Rao Q',mosaic='Between-footprint variation')[x])
 ax.set_ylabel(dict(layers='Effective layers',mosaic='Between-footprint variation',sep_both='Mean upper-use gap')[y])
 ax.text(.96,.94 if u@v<0 else .06,'n = %d    partial ρ = %+.2f'%(len(g),np.corrcoef(u,v)[0,1]),transform=ax.transAxes,ha='right',va='top' if u@v<0 else 'bottom',bbox=dict(facecolor='white',alpha=.8,edgecolor='none'))
fig.text(.06,.035,'Axes are residual ranks. A–B adjust for area and diameter threshold. Orange indicates mixed woody or regional estimates.',fontsize=9)
fig.savefig('Tree31.pdf',metadata={'CreationDate':None})
