from structure import *
import matplotlib.pyplot as plt
r=pd.read_csv('models_structure.csv').query("scenario=='primary' and endpoint=='response' and case=='main' and rho==.02").set_index('environment')
h=pd.read_csv('holdouts.csv').query("case=='main' and score=='all'").set_index('feature')
fig,(ax,bx)=plt.subplots(1,2,figsize=(9,6.7))
fig.subplots_adjust(left=.24,right=.97,wspace=.18,bottom=.14,top=.85)
fig.text(.04,.94,'Acoustic PC1 and forest structure',fontsize=17,weight='bold')
fig.text(.04,.895,'10 landscapes   /   16 recurring species   /   45 held-out landscape pairs',fontsize=11)
labels=[]
for j,key in enumerate(primary+extra[-7:]):
 y=j+(j>=8)
 c='#086b64' if j<8 else '#974414'
 a=r.loc[key]
 ax.errorbar(a.pc1,y,xerr=a.hi-a.pc1,fmt='o',ms=5,color=c)
 v=h.loc[key]
 bx.plot([v.control,v.full],[y,y],color='0.65')
 bx.plot(v.control,y,'o',mfc='white',mec=c,ms=6)
 bx.plot(v.full,y,'o',color=c,ms=5)
 labels.append(['Trough depth','Heterogeneity'][j-6] if 6<=j<=7 else f'{int(key[1:] if j<6 else key[4:])}–{int(key[1:] if j<6 else key[4:])+5} m')
for ax0 in [ax,bx]:
 ax0.set_ylim(15.8,-.8)
 ax0.spines[['top','right','left']].set_visible(False)
 ax0.axhline(8,color='0.82')
 ax0.tick_params(axis='y',length=0)
ax.set_yticks([*range(8),*range(9,16)],labels)
bx.set_yticks([])
ax.axvline(0,ls=':',color='0.35')
bx.axvline(h.zero_change.iloc[0],ls=':',color='0.35')
ax.set_title('Interaction (approx. 95% interval)',fontsize=11)
bx.set_title('Held-out mean absolute error',fontsize=11)
ax.set_xlabel('Change in log odds per SD × SD')
bx.set_xlabel('○  Wing + mass    ●  With PC1    ⋮  No change')
fig.text(.043,.678,'Footprints',rotation=90,color='#086b64',weight='bold')
fig.text(.043,.265,'Grid',rotation=90,color='#974414',weight='bold')
fig.text(.04,.025,'Error measures changes in signed species differences in upper capture share. Lower is better.',fontsize=10)
fig.savefig('structure.png',dpi=165)
fig.savefig('overview.png',dpi=75)
