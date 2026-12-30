from spatial import *
s=pd.read_csv('../prey_sonar_v1/sites.csv')
t=pd.read_csv('../prey_sonar_v1/species.csv',index_col=0).loc[r['keys']]
c=pd.read_csv('../prey_sonar_v1/cells.csv.gz')
g=pd.read_csv('../wooded_sonar_v1/grid.csv.gz')
c['tree']=g.tree/g.area
for name,sel in [('insect',(t.diet_invertebrate_pct>=90)&t.diet_primary),('direct',(t.diet_invertebrate_pct>=90)&t.diet_primary&(t.direct==1)),('aerial',t.foraging_group=='aerial')]:
 m=r['mask'][sel.values].astype(float)
 n=m.sum(0);c['n'+name]=n
 c[name]=m.T@t.voice_low.values[sel]/np.where(n>=3,n,np.nan)
u=pd.read_csv('uk.csv').set_index('SITECODE').loc['T12']
s.loc[s.Plot_ID==1670,['Latitude','Longitude','cell','cover3']]=[u.lat,u.lon,u.cell,u.cover3]
for col in s.columns[s.columns.get_loc('id'):-1]:s.loc[s.Plot_ID==1670,col]=c.loc[int(u.cell),col]
s.to_csv('sites_fixed.csv',index=False)
out=[]
exec('def test'+open('../prey_sonar_v1/tests.py').read().split('def test')[1].split('for tag,z in')[0])
import itertools
for label,x in [('old',pd.read_csv('../prey_sonar_v1/sites.csv')),('fixed',s),('omit',s[s.Plot_ID!=1670])]:
 for o in ['stems','tree','cover3']:test(x,label,'insect',o)
a=pd.DataFrame(out,columns='tag y density studies cells pairs informative sparse open interaction score_p min_drop max_drop'.split())
a.to_csv('audit.csv',index=False);print(a.round(3).to_string(index=False))
