import numpy as np,pandas as pd,matplotlib.pyplot as plt
a=pd.read_csv('profiles.csv').query("scenario=='primary'")
v=pd.read_csv('components.csv').iloc[:4]
h=pd.read_csv('prediction.csv').query("case=='main' and score=='all'").set_index('model')
fig=plt.figure(figsize=(10,5.4))
fig.text(.06,.93,'Upper-canopy density and internal troughs covary',weight='bold',fontsize=17)
fig.text(.06,.87,'18,453 matched GEDI shots   /   10 landscapes   /   16 recurring bat species',fontsize=11)
ax=fig.add_axes([.08,.18,.38,.59]);bx=fig.add_axes([.65,.54,.32,.23]);cx=fig.add_axes([.65,.17,.32,.22])
teal='#007269';blue='#32578c';rust='#a54823'
x=a.d30;y=a.gap7
ax.plot(sorted(x),np.polyval(np.polyfit(x,y,1),sorted(x)),color='#a9bec6',lw=1.5)
ax.scatter(x,y,c=teal,s=38)
for r in a.itertuples():
 dx,dy={'Pinkaiti':(-6,-5),'Paranapiacaba':(6,-5),'Mocoa':(-8,4),'RioDoce':(6,1),'Madre_Selva':(-10,6),'BDFFP':(-8,4),'Paracou':(-7,-1),'Rio_Itaya':(-5,-12)}.get(r.f,(6,0))
 ax.annotate(r.f.replace('_',' '),(r.d30,r.gap7),(dx,dy),textcoords='offset points',fontsize=8.5,ha='right' if dx<0 else 'left',va='center')
ax.set(xlabel='Mean PAVD at 30–35 m (m²/m³)',ylabel='Relative trough depth',xlim=(.004,.065),ylim=(.003,.046))
ax.set_title('A   Matched footprints     r = 0.87',loc='left',fontsize=11,weight='bold')
bx.axvline(0,color='0.5',ls=':')
for i,r in enumerate(v.itertuples()):
 bx.errorbar(r.beta,3-i,xerr=r.hi-r.beta,fmt='o',color=[teal,teal,blue,rust][i],ms=5)
bx.set_yticks(range(4),['Difference','Shared','Trough | density','Density | trough'])
bx.set_ylim(-.5,3.5);bx.set_title('B   PC1 interaction and 95% interval',loc='left',fontsize=11,weight='bold')
cx.axvline(h.zero_change.iloc[0],color='0.4',ls=':')
for i,name in enumerate(['joint','density','gap','shared']):
 z=h.loc[name,'mae']
 cx.plot(z,i,'o',color=blue if i==3 else teal)
 cx.text(z+.003,i,f'{z:.3f}',va='center',fontsize=9)
cx.set(xlim=(.28,.41),ylim=(-.5,3.5),xlabel='Mean absolute error')
cx.set_yticks(range(4),['Joint','Density','Trough','Shared'])
cx.set_title('C   Held-out error across 45 pairs',loc='left',weight='bold',fontsize=11)
for z in [ax,bx,cx]:
 z.spines[['right','top']].set_visible(False);z.tick_params(labelsize=9)
fig.text(.06,.023,'B uses standardized log-odds interactions. In C, the dotted line marks zero predicted change in signed species differences.',fontsize=9)
fig.savefig('matched.png',dpi=170)
fig.savefig('preview.png',dpi=85)
