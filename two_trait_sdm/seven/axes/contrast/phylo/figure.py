import numpy as np,pandas as pd,matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#93a6ae','axes.titleweight':'bold','text.color':'#1f3544','axes.labelcolor':'#1f3544'})
r=pd.read_csv('models.csv').query("rho==.02 and run=='mean'")
fig,ax=plt.subplots(1,3,figsize=(12,4.3),layout='constrained',gridspec_kw={'width_ratios':[.95,1.15,1.15]})
c=['#bb622e','#08756e']
w=pd.read_csv('pca.csv').iloc[0,:3].values
a=ax[0];a.barh([0,1,2],w,color=[c[1]]*3,height=.49)
a.set_yticks([0,1,2],['Bandwidth','Peak frequency','Duration'])
a.set(xlim=(-.85,.85),ylim=(2.6,-.6),xlabel='PC1 weight')
a.axvline(0,color='#879ca8',lw=.8)
a.set_title('A   Search calls · 84.2%',loc='left')
for j,b in enumerate(w):a.text(b/2,j,f'{b:+.2f}',color='white',va='center',ha='center',weight='bold')
for i,end in enumerate(['rank','response']):
 a=ax[i+1];a.axvline(0,color='#879ca8',lw=1,ls=':')
 for j,s in enumerate(['main','family','n10','AR']):
  for k,t in enumerate(['digit','PC1']):
   v=r[(r.endpoint==end)&(r['case']==s)&(r.term==t)].iloc[0]
   y=j+(k-.5)*.27
   a.plot([v.lo,v.hi],[y,y],lw=1.6,c=c[k])
   a.scatter(v.beta,y,s=32,c=c[k],label=['Digit ratio','Acoustic PC1'][k] if j==0 else None)
 a.set_yticks(range(4),['All taxa','Phyllostomids','≥10 records','+ Aspect ratio'] if i==0 else ['']*4)
 a.set_ylim(3.5,-.5);a.set_title(['B   Vertical rank','C   Response to foliage centroid'][i],loc='left')
 a.set_xlabel(['Fractional rank per SD','Interaction in log odds'][i])
fig.legend(*ax[1].get_legend_handles_labels(),loc='outside lower center',ncol=2,frameon=False)
fig.savefig('phylo.png',dpi=175);fig.savefig('small.png',dpi=75)

