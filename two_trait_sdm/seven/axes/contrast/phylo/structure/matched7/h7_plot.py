import matplotlib.pyplot as plt,numpy as np,pandas as pd
r=pd.read_csv('h7_tests.csv').query("subset=='all'").set_index('config')
o=pd.read_csv('pc7_tests.csv').query("scenario=='main' and subset=='all' and model=='integrated'").iloc[0]
v=pd.DataFrame([o,*[r.loc[k] for k in [2,1,0,7]]])
fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(11.5,4.6),gridspec_kw={'width_ratios':[1.1,.95,1.05]})
fig.subplots_adjust(left=.15,right=.98,top=.75,bottom=.24,wspace=.31)
fig.text(.025,.92,'Vertical order transfers better than spacing changes',weight='bold',fontsize=16)
fig.text(.025,.835,'Seven 5 m layers   /   10 landscapes   /   45 forest pairs   /   205 comparisons retaining observed order',fontsize=11)
teal='#006c62';red='#b54720';blue='#305886'
y=np.arange(5)[::-1]
ax.set_yticks(y,['Previous SDM','No environment','No PC1 × density','Full hierarchy','Reduced hierarchy'])
for i,(z,field,title,base) in enumerate([(ax,'rank','A    Order accuracy',.5),(bx,'direction','B    Stretch direction',.5),(cx,'error','C    Change MAE',o.change)]):
 z.axvline(base,color='.55',ls=':',lw=1.2)
 if i:z.set_yticks([])
 for j,f in enumerate(v[field]):
  z.plot(f,y[j],'o',ms=7,color=teal if j==3 else (red if j==4 else blue))
  z.text(f+.009 if i<2 else f+.003,y[j],f'{f:.1%}' if i<2 else f'{f:.3f}',va='center',fontsize=9)
 z.set_ylim(-.6,4.6)
 z.set_title(title,loc='left',fontsize=11,weight='bold')
 z.spines[['top','right','left']].set_visible(False)
 z.tick_params(length=0,labelsize=9)
 z.set_xlabel(['Higher is better','Higher is better','Lower is better'][i])
ax.set_xlim(.48,.96);bx.set_xlim(.38,.74);cx.set_xlim(.253,.37)
fig.text(.025,.065,'Dotted lines show 50% in A and B, and the constant-spacing error in C. No predicted change receives half credit in B.',fontsize=9)
fig.savefig('h7.png',dpi=165);fig.savefig('preview.png',dpi=80)
