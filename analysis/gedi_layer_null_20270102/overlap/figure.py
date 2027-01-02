import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
mpl.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlepad':14,'pdf.fonttype':42})
s=pd.read_csv('../sdm/scores.csv').query("pool=='sdm' and model=='integrated' and method=='capture'").pivot(index='forest',columns='species',values='observed_share')
names=['phyllostomus_elongatus','phyllostomus_hastatus','lophostoma_silvicola']
s=s[names].dropna(subset=names[:2])
colors=['#27365A','#C34C23','#008173']
fig,axs=plt.subplots(2,2,figsize=(11,7.5))
fig.subplots_adjust(left=.115,right=.96,top=.86,bottom=.1,hspace=.55,wspace=.35)
fig.text(.045,.946,'Which species share the same space?',fontsize=20,weight='bold')
a,b,c,d=axs.flat
a.set_title('A   Shared forests, different strata')
for i,(key,col) in enumerate(zip(names,colors)):
 a.scatter(np.arange(len(s))+.17*(i-1),s[key],s=55,color=col,label=key.split('_')[1])
a.set_xticks(range(len(s)),['Amana','BDFFP','Catuaba','Madre Selva','Paracou'],fontsize=9)
a.set_ylabel('Observed upper share');a.set_ylim(-.07,1.27);a.set_yticks([0,.25,.5,.75,1]);a.legend(ncol=3,frameon=False,loc='upper center',columnspacing=1,handletextpad=.2,fontsize=9)
b.set_title('B   Overlap with P. elongatus')
p=pd.read_csv('pairs.csv').query("mode=='matched' and method=='capture' and groups>=3")
for name,col in zip(names[1:],colors[1:]):
 v=p[((p.i==names[0])&(p.j==name))|((p.j==names[0])&(p.i==name))].iloc[0]
 b.plot([0,1],[v.D2,v.obs],'-o',color=col,lw=2.4)
 b.text(1.04,v.obs,name[0].upper()+'. '+name.split('_')[1],color=col,va='center',style='italic')
 b.scatter(1,v.pred,marker='x',color=col,s=65)
b.set_xlim(-.1,1.55);b.set_ylim(.2,1.05);b.set_ylabel("Schoener D");b.set_xticks([0,1],['Forest only','Forest × layer']);b.text(.02,.07,'×   Model estimate',transform=b.transAxes)
c.set_title('C   Partner rankings across 160 pairs')
c.scatter(p.D2,p.obs,c='#355988',s=19,alpha=.58)
c.plot([0,1],[0,1],color='grey',ls=':');c.set_xlabel('Forest-only overlap');c.set_ylabel('Layer-resolved overlap')
c.text(.02,.93,'689 of 2,247 orderings reversed',transform=c.transAxes)
d.set_title('D   Functional diversity between layers')
f=pd.read_csv('fd_summary.csv').query("method!='all'").sort_values(['axis','method'],ascending=False)
for k,v in enumerate(f.itertuples()):
 d.plot([v.null*100,v.between*100],[k,k],color='#b2b7bd',lw=2)
 d.scatter(v.null*100,k,color='#82868a',label='Shuffled' if not k else None)
 d.scatter(v.between*100,k,color='#008173',s=52,label='Observed' if not k else None)
d.set_yticks(range(4),[a.title()+' / '+m for a,m in zip(f.axis,f.method)],fontsize=9);d.set_ylim(4,-.55);d.set_xlim(0,12);d.legend(frameon=False,ncol=2,loc='lower center');d.set_xlabel('Between-layer share of pooled Rao Q (%)')
fig.savefig('Overlap.pdf',metadata={'CreationDate':None})
