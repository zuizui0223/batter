import pandas as pd,numpy as np
s=pd.read_csv('sites.csv')
exec(open('tests.py').read().split('for tag,z in')[0])
z=s.merge(pd.read_csv('sources.csv')[['DataSource_ID','End']])
for tag,d in [('recent',z[z.End>=2007]),('recent_night',z[(z.End>=2007)&z.group.isin(['moth','mosquito'])]),('one',z[np.isfinite(z.stems)].sort_values('Plot_ID').drop_duplicates(['DataSource_ID','cell'])),('variable',z[z.groupby('DataSource_ID').insect.transform('nunique')>1])]:
 for o in ['stems','tree','cover3']:test(d,tag,'insect',o)
pd.DataFrame(out,columns='tag y density studies cells pairs informative sparse open interaction score_p min_drop max_drop'.split()).to_csv('subsets.csv',index=False)
