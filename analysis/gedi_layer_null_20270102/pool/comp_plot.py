import numpy as np,pandas as pd,matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
d=pd.read_csv('comp_units.csv').query("sample=='all'").copy()
d['method']=d.block.str.split('|').str[1]
d['delta']=100*(d.close_opp-d.close_aligned)
g=d.groupby(['method','forest']).delta.mean().reset_index().sort_values('delta')
e=pd.read_csv('comp_examples.csv').query("subset=='all' and method=='acoustic'")
assert e.pair.nunique()==3 and len(g)==8
rows=[]
for q in ['none']+sorted(e.pair.unique()):
 v=g[~g.forest.isin(e.loc[e.pair==q,'forest'])]
 rows.append([q,len(v),v.delta.mean()])
pd.DataFrame(rows,columns='remove_forests_with_pair forests delta_pp'.split()).to_csv('comp_dependence.csv',index=False)
f,(a,b)=plt.subplots(1,2,figsize=(10.5,4.8))
z=pd.read_csv('comp_null.csv').query("subset=='all' and threshold==.1 and metric=='opposed'").set_index('null').loc[['climate','fixed','local']]
for i,r in enumerate(z.itertuples()):
 a.plot([100*r.q025,100*r.q975],[i,i],lw=3,c='#87959d')
 a.scatter(100*r.expected,i,c='white',edgecolors='#637480',zorder=4)
a.axvline(100*z.observed.iloc[0],color='#007460',lw=2)
a.set_yticks(range(3),['Climate pool','Incidence fixed','Species list fixed'])
a.set_ylim(2.5,-.5);a.set_xlabel('Opposing pairs among close records (%)')
a.set_title('A   All trait differences',loc='left',weight='bold')
b.axvline(0,color='#657481',lw=.8)
for i,r in enumerate(g.itertuples()):
 color='#007460' if r.method=='acoustic' else '#bc5929'
 b.plot([0,r.delta],[i,i],color=color);b.scatter(r.delta,i,color=color)
b.set_yticks(range(len(g)),g.forest);b.set_xlabel('Opposing minus aligned (percentage points)')
b.set_title('B   Both differences ≥ 0.5 SD',loc='left',weight='bold')
f.subplots_adjust(left=.15,right=.98,top=.81,bottom=.25,wspace=.57)
f.text(.04,.93,'Do contrasting sonar and wing traits lead to similar layer use?',weight='bold',size=15)
f.text(.04,.036,'Close records differ by ≤10 percentage points in upper-layer use. A shows the observed share (green) and null means with 95% ranges.\nB compares close-use rates within matched surveys. Green indicates acoustic surveys (three distinct opposing pairs), orange capture.',size=8.5)
f.savefig('Compensation.pdf')
