from test import *
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b8c3cc','axes.titleweight':'bold','text.color':'#182f42'})
fig,ax=plt.subplots(1,3,figsize=(12,4),layout='constrained')
a,b,c=ax
all_d=sample(5); mask=all_d.f.isin(['Madre_Selva','BDFFP']); d=all_d[mask].copy(); d[['q'+str(i) for i in range(7)]]=fit(all_d[~mask],d,'split10','joint',.1)[1]
for f,color in [('Madre_Selva','#cc5b29'),('BDFFP','#17696c')]:
 v=d[(d.f==f)&(d.key=='artibeus_lituratus')]
 assert len(v)==1
 a.plot(v[['q'+str(i) for i in range(7)]].values[0]*100,Z,'o-',color=color,label=f.replace('_',' '))
a.legend(frameon=False,fontsize=9);a.set(xlabel='Predicted share (%)',ylabel='Height bin (m)',yticks=Z,yticklabels=[f'{i}–{i+5}' for i in range(0,35,5)],xlim=(0,None))
a.set_title('A   A. lituratus across forests',loc='left')
e=pd.read_csv('pair.csv').query("model=='joint' and stable==1")
v=aggregate(e)*100
b.plot([-65,65],[-65,65],ls='--',lw=1,color='gray')
b.axhline(0,color='lightgray');b.scatter(v.delta,v.estimate,s=26,alpha=.8,color='#17696c')
b.set(xlabel='Observed change (pp)',ylabel='Predicted change (pp)',xlim=(-70,70),ylim=(-70,70))
b.set_title('B   Change in separation',loc='left')
r=pd.read_csv('weighting.csv').query("model=='joint'")
for i,field in enumerate(['change','magnitude']):
 c.barh(np.arange(3)+i*.35,100*r[field],height=.33,color=['#cc5b29','#17696c'][i],label=['Observed','Predicted'][i])
c.set_yticks(np.arange(3)+.175,['Forest pairs','Omit most\nfrequent pair','Species pairs'])
c.set(xlabel='Mean absolute change (pp)',xlim=(0,32),ylim=(3.6,-.5));c.legend(frameon=False,loc='lower right',fontsize=9)
c.set_title('C   Variation across forests',loc='left')
fig.savefig('figure7.png',dpi=170);fig.savefig('quick.png',dpi=76)
print(v[['delta','estimate']].agg(['min','max']))
