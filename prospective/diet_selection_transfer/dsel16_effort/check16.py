import numpy as np,pandas as pd,matplotlib.pyplot as plt
def read(n):return pd.read_table(n+'16.tsv')
d=read('scores').query("setup=='local'")
raw=read('predictions')
out=[]
for k,b in d.groupby('rank'):
 x=b.pivot(index=['colony','round'],columns='strategy',values='loss').dropna()
 assert len(x)==6
 v=x.groupby(level=0).mean().mean()
 print(k,100*(1-v.mixed/v.single),(x.mixed<x.single).sum())
 for i,row in x.iterrows():
  out.append(dict(rank=k,colony=i[0],r=i[1],within=100*(1-row['within']/row.single),mixed=100*(1-row.mixed/row.single),swap=100*(1-row.mixed/row['within'])))
 assert np.allclose(x.within/x.single*x.mixed/x.within,x.mixed/x.single)
pd.DataFrame(out).to_csv('paired16.tsv',sep='\t',index=False)
assert len(read('alignment'))==14425
assert len(raw[raw.strategy=='within'])==24
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.7))
cl=['#087369','#bd532b']
tab=[]
for j,(file,idx,name) in enumerate([('contrast',['s','t'],'Trap vs trap'),('guano_contrast',['c','t'],'Guano vs remote trap')]):
 t=read(file)
 if j==0:t=t[t.c1!=t.c2]
 for gap in [1,2,3,4]:
  x=t[t.gap==gap].groupby(idx)[['sync','shift']].mean()
  tab.append(dict(test=name,gap=gap,n=len(x),wins=(x['sync']>x['shift']).sum(),same=x['sync'].mean(),shifted=x['shift'].mean(),delta=(x['sync']-x['shift']).mean()))
 r=pd.DataFrame(tab[-4:])
 a.plot(r.gap,r.delta,marker='o',lw=2,color=cl[j],label=name)
a.axhline(0,color='#59666c',lw=.7)
a.set(xticks=[1,2,3,4],xlabel='Offset in sampling rounds',ylabel='Jaccard similarity, same minus shifted')
a.legend(frameon=False,loc='upper left',fontsize=9)
for j,(k,name) in enumerate([('label','Species label'),('four','Four ranks')]):
 s=pd.DataFrame(out).query('rank==@k').sort_values(['r','colony'])
 b.scatter(s.swap,np.arange(6)+.23*(j-.5),color=cl[j],label=name,s=38)
b.set(yticks=range(6),yticklabels=[f'{x.colony}  R{x.r}' for x in s.itertuples()],xlabel='Log loss reduction with a remote trap (%)')
b.invert_yaxis()
b.axvline(0,color='#59666c',lw=.8)
b.legend(loc='upper center',bbox_to_anchor=(.5,-.17),ncol=2,frameon=False,fontsize=9)
for ax,title in zip([a,b],['A   Timing and species overlap','B   Replacing one of two local traps']):
 ax.set_title(title,loc='left',weight='bold',pad=14)
 ax.spines[['top','right']].set_visible(False)
 ax.grid(alpha=.15)
fig.subplots_adjust(left=.1,right=.97,bottom=.24,top=.86,wspace=.28)
for gap in [1,2,3,4]:
 t=read('local_contrast')
 x=t[t.gap==gap].groupby(['c','t'])[['sync','shift']].mean()
 tab.append(dict(test='Guano vs local trap',gap=gap,n=len(x),wins=(x['sync']>x['shift']).sum(),same=x['sync'].mean(),shifted=x['shift'].mean(),delta=(x['sync']-x['shift']).mean()))
from itertools import combinations,product
u=read('all_guano').set_index(['c','t','r','j']).J
ss=read('local_contrast').groupby('c').t.unique()
rows=[]
for a0,b0 in combinations(ss.index,2):
 for s,t in product(ss[a0],ss[b0]):
  for i,j in combinations(range(2,8),2):
   def gain(c,k):
    return (u[c,k,i,i]+u[c,k,j,j]-u[c,k,i,j]-u[c,k,j,i])/2
   try:
    loc=(gain(a0,s)+gain(b0,t))/2
    rem=(gain(a0,t)+gain(b0,s))/2
   except KeyError:continue
   rows.append(dict(pair=a0+'_'+b0,s=s,t=t,i=i,j=j,gap=j-i,local=loc,remote=rem,diff=loc-rem))
e=pd.DataFrame(rows)
e.to_csv('reciprocal16.tsv',sep='\t',index=False)
for gap in [1,2,3]:
 z=e[e.gap==gap].groupby(['pair','s','t'])[['local','remote','diff']].mean()
 print(gap,len(z),sum(z['diff']>0),z.mean().values,z.groupby(level=0).mean())
pd.DataFrame(tab).to_csv('gap16.tsv',sep='\t',index=False)
r=pd.DataFrame(tab[-4:])
a.plot(r.gap,r.delta,marker='s',lw=1.8,color='#414979',label='Guano vs local trap')
a.legend(frameon=False,loc='upper left',fontsize=9)
fig.savefig('DSEL16.png',dpi=190)
