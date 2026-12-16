import pandas as pd,numpy as np,matplotlib.pyplot as plt
def read(n):return pd.read_table(n+'17.tsv')
x=read('records')
assert not x.duplicated(['Species_Name','c','r']).any()
assert all(int(i).bit_count()==n for i,n in zip(x.pattern,x.bottles))
v=x.groupby(['Species_Name','r']).positive.sum().unstack(fill_value=0)
past=(v.cumsum(axis=1)-v).stack()
assert np.array_equal(past.reindex(pd.MultiIndex.from_frame(x[['Species_Name','r']])).values,x.history)
d=x[x.bottles>0]
assert (len(d),d.positive.sum(),x.positive.sum())==(5996,138,622)
for field,tag in [('bottles','local'),('pattern','same_bottles_exact_ids')]:
 t=d.groupby(['c','r',field]).lep.transform('mean')
 assert np.isclose(t[d.positive>0].sum(),read('sensitivity').set_index('test').loc[tag,'expected'])
for file in ['orders','families']:
 b=read(file)
 assert np.isclose(b.expected.sum(),b.obs.sum())
assert read('forecast').query("scope=='trapped' and model=='base'").hits.sum()==42
q=read('contexts')
assert q.obs.sum()==86 and len(q)==17
fig,(a,b)=plt.subplots(1,2,figsize=(11,5.7),gridspec_kw={'width_ratios':[1.25,1]})
for c,col in zip(['BE','FL','NP'],['#166b73','#cb662e','#575394']):
 w=q[q.c==c]
 a.hlines(w.index,w.exp,w.obs,color=col,alpha=.65,lw=2)
 a.scatter(w.obs,w.index,c=col,s=40,zorder=3)
a.scatter(q.exp,q.index,facecolor='white',edgecolor='#344858',s=35,zorder=4,label='Expected')
a.scatter([],[],c='#166b73',s=38,label='Observed (color by colony)')
a.set(yticks=q.index,yticklabels=[f'{v.c}   R{v.r}' for v in q.itertuples()],xticks=range(0,11,2),xlabel='Lepidoptera detections')
a.invert_yaxis()
a.legend(loc='upper left',bbox_to_anchor=(-.12,-.13),frameon=False,ncol=2,fontsize=9)
vals=[read('sensitivity').set_index('test').loc['local','ratio'],read('orders').set_index('taxon').loc['Diptera','ratio'],read('families').set_index('taxon').loc['Noctuidae','ratio']]
ex=[read('sensitivity').set_index('test').loc['same_bottles_exact_ids','ratio']]+[read(n).set_index('tag').loc['exact','ratio'] for n in ['Diptera','Noctuidae']]
for j,(arr,col,title) in enumerate([(vals,'#166b73','Same bottle count'),(ex,'#d48b43','Same exact bottles')]):
 y=np.arange(3)+.29*(j-.5)
 b.barh(y,arr,color=col,height=.26,label=title)
 for yi,u in zip(y,arr):b.text(u+.06,yi,f'{u:.2f}',va='center',fontsize=10)
b.set(yticks=range(3),yticklabels=['Lepidoptera','Diptera','Noctuidae\nwithin Lep.'],xlim=(0,4.2),xlabel='Observed / expected')
b.axvline(1,ls='--',lw=1,color='#344858')
b.invert_yaxis()
b.legend(loc='upper left',bbox_to_anchor=(-.24,-.13),frameon=False,ncol=2,fontsize=9)
for ax,title in [(a,'A   Local trap frequency matched'),(b,'B   Matching trap and time slot')]:
 ax.set_title(title,weight='bold',loc='left',pad=12)
 ax.spines[['left','top','right']].set_visible(False)
 ax.set_axisbelow(True)
 ax.grid(axis='x',alpha=.2)
 ax.tick_params(axis='y',length=0,labelsize=9)
fig.subplots_adjust(left=.095,right=.97,wspace=.37,bottom=.21,top=.89)
fig.savefig('DSEL17.png',dpi=190)
