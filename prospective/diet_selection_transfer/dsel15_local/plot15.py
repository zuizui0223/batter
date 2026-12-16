import pandas as pd, numpy as np, matplotlib.pyplot as plt
g=pd.read_table('gains15.tsv').query("scope=='all' and C==1 and omit==0 and base!='day'")
m=pd.read_table('matched_gain15.tsv')
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.7))
for j,(k,col,title) in enumerate([('label','#1a687d','Species label'),('four','#bc632c','Four ranks')]):
 x=g[g.scale==k].set_index('model').loc[['other','regional','both'],'gain']
 y=np.arange(3)+.34*(j-.5)
 a.barh(y,x,color=col,height=.28,label=title)
 for u,v in zip(y,x):a.text(v+.06,u,f'{v:+.2f}',va='center',size=9)
 t=m[m.scale==k].sort_values(['round','colony'])
 b.scatter(t.gain_pct,np.arange(6)+.22*(j-.5),color=col,s=45)
a.set(yticks=range(3),yticklabels=['Other sites\nvs history','All sites\nvs history','Local deviation\nvs all sites'],xlim=(-.4,4.2),xlabel='Reduction in log loss (%)')
b.set(yticks=range(6),yticklabels=[f'{r.colony}   R{r.round}' for r in t.itertuples()],xlabel='Reduction in log loss with local site (%)')
for ax,heading in zip([a,b],['A   Shared and local information','B   Two sites in each prediction']):
 ax.invert_yaxis()
 ax.spines[['top','right','left']].set_visible(False)
 ax.axvline(0,color='#526368',lw=.8)
 ax.set_axisbelow(True)
 ax.grid(axis='x',alpha=.16)
 ax.set_title(heading,loc='left',weight='bold',pad=16)
 ax.tick_params(axis='y',length=0)
fig.legend(loc='lower center',ncol=2,frameon=False)
fig.subplots_adjust(left=.15,right=.96,bottom=.22,top=.86,wspace=.33)
fig.savefig('DSEL15.png',dpi=180)
