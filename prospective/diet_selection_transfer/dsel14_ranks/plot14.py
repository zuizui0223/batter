import pandas as pd, numpy as np, matplotlib.pyplot as plt
r=pd.read_table('gains14.tsv').query("scope=='all' and C==1 and baseline=='history'")
d=pd.read_table('scores14.tsv').query("order=='all_Label' and scope=='all' and C==1").pivot(index=['colony','round'],columns='model',values='logloss')
out=[]
for b,a in [('other','current'),('nested_other','nested_Label'),('history','current'),('history','nested_Label')]:
 for omit in [None,5,6,7]:
  x=d if not omit else d.drop(omit,level=1)
  z=x.groupby(level=0).mean().mean()
  out.append([b,a,omit or 'none',100*(1-z[a]/z[b]),sum(x[a]<x[b]),len(x)])
t=pd.DataFrame(out,columns='baseline model excluded_test_round gain_pct wins n'.split())
print(t.round(3))
t.to_csv('influence14.tsv',sep='\t',index=False)
fig,axes=plt.subplots(1,2,figsize=(11,4.7),gridspec_kw={'width_ratios':[1,1.15]})
ax,b=axes
names=['Order','Family','Genus','Label']
y=np.arange(5)
for j,(color,label) in enumerate([('#91adc3','Target varies with rank'),('#006c66','Target fixed at species label')]):
 sub=[r[(r.order=='all_'+('Label' if j else k))&(r.augmented==('fixed_'+k if j else 'current'))].iloc[0] for k in names]
 if j:sub.append(r[(r.order=='all_Label')&(r.augmented=='nested_Label')].iloc[0])
 for i,row in enumerate(sub):
  pos=i+(.17 if j else -.17) if i<4 else i
  ax.barh(pos,row.reduction_pct,height=.30,color=color,label=label if i==0 else None)
  ax.text(row.reduction_pct+.06,pos,f'{row.reduction_pct:.2f}',va='center',fontsize=9)
ax.set(yticks=y,yticklabels=names[:3]+['Species label','All four'],xlim=(0,3.8),xlabel='Log loss reduction vs history (%)')
ax.invert_yaxis()
ax.legend(loc='upper left',bbox_to_anchor=(0,-.18),ncol=1,frameon=False,fontsize=9)
v=100*(1-d.current/d.other)
b.barh(range(8),v,color=['#006c66' if x>0 else '#c16a38' for x in v],height=.61)
b.axvline(0,color='#364957',lw=1)
b.set(yticks=range(8),yticklabels=[f'{c}  R{n}' for c,n in d.index],xlabel='Log loss reduction vs other colonies (%)',xlim=(-1.6,3.7))
b.invert_yaxis()
b.text(.5,-.24,'Negative favors other colonies   /   Positive favors local',transform=b.transAxes,ha='center',fontsize=9)
for a,title in zip(axes,['A   Night trap predictors','B   Local advantage by test occasion']):
 a.set_title(title,loc='left',weight='bold',pad=14)
 a.spines[['top','right','left']].set_visible(False)
 a.tick_params(axis='y',length=0)
 a.set_axisbelow(True)
 a.grid(axis='x',alpha=.2)
fig.subplots_adjust(left=.12,right=.97,top=.86,bottom=.29,wspace=.36)
fig.savefig('DSEL14.png',dpi=190)
