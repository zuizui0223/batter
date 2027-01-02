import pandas as pd,numpy as np
import matplotlib.pyplot as plt
rng=np.random.default_rng(198)
r=pd.read_csv('partner.csv').query('eps==0')
u=pd.read_csv('use.csv')
def by(g,k):return g.groupby(['forest','model'])[k].mean().unstack()
rows=[]
for name,a in [('partner',by(r,'accuracy')),('upper',by(u,'mae')),('history',by(u,'repeat_mae'))]:
 if name=='partner':a['horizontal']=r.groupby('forest').baseline.mean()
 if name=='history':a['history']=u.groupby('forest').history_mae.mean()
 for m in a.columns:
  v=(a.integrated-a[m])*(1 if name=='partner' else -1)
  rows.append([name,m,len(v),a[m].mean(),v.mean(),*np.quantile(rng.choice(v,(9999,len(v))).mean(1),[.025,.975]),(v>1e-8).sum()])
o=pd.DataFrame(rows,columns='target comparison n score gain lo hi wins'.split());print(o.round(4))
o.to_csv('gain.csv',index=False)
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10,'pdf.fonttype':42})
p=pd.read_csv('sound.csv').query('model=="one" and trait=="low"').set_index('environment')
fig,ax=plt.subplots(1,3,figsize=(13,4.7));fig.subplots_adjust(left=.1,right=.98,top=.77,bottom=.23,wspace=.48)
fig.text(.04,.93,'What transfers to a new forest?',size=18,weight='bold')
fig.text(.04,.855,'A   Within-species contrasts across forests                       B–C   Leave-one-forest-out predictions across 20 forests',size=10)
a,b,c=ax
a.axvline(0,ls=':',color='gray')
for i,j in enumerate(['height','layers','gap','middle','mosaic']):
 z=p.loc[j];a.plot([z.iqr_lo*100,z.iqr_hi*100],[i,i],lw=2,color='#2e5576');a.scatter(z.iqr_effect*100,i,color='#007f72',s=40,zorder=3)
a.set_yticks(range(5),['Height','Layers','Gap fraction','Mid density','Profile variation']);a.invert_yaxis();a.set_xlabel('Change in low–high frequency\nupper-use difference (pp)')
d=by(r,'accuracy');d['horizontal']=r.groupby('forest').baseline.mean()
for i,j in enumerate(['horizontal','wing','additive','integrated']):
 b.scatter(i+np.linspace(-.12,.12,len(d)),100*d[j],s=15,color='#a5bdca')
 b.scatter(i,100*d[j].mean(),c='#ad471c',s=55,marker='D',zorder=4)
b.set_xticks(range(4),['Map','Wing','Additive','Full'],rotation=18);b.set_ylabel('Correct partner order (%)')
f=pd.read_csv('fd.csv').query("model=='integrated' or (model=='flat' and pool=='sdm')")
for i,k in enumerate(['sound','wing']):
 v=f[f.axis==k];vals=[v[(v.pool==pool)&(v.model==m)].MAE.iloc[0] for pool,m in [('sdm','flat'),('sdm','integrated'),('regional','integrated'),('known','integrated')]]
 c.bar(np.arange(4)+.35*(i-.5),vals,width=.34,color=['#007f72','#345583'][i],label=['Acoustic','Wing'][i])
c.set_xticks(range(4),['Flat','SDM','Regional','Known'],rotation=18);c.set_ylabel('Layer contrast MAE (Rao Q)');c.legend(frameon=False,loc='upper right',fontsize=8);c.set_ylim(0,.6)
for axis,title in zip(ax,['A   Frequency response','B   Partner rankings','C   Functional diversity']):axis.set_title(title,weight='bold',loc='left',pad=12)
fig.text(.04,.035,'A   Interquartile contrasts with 95% credible intervals, one environment variable at a time.   B   Diamonds are forest means.   C   Known supplies the local species list.',size=9)
fig.savefig('Transfer.pdf',metadata={'CreationDate':None})
