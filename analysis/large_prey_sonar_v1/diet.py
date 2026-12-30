import pandas as pd,numpy as np,itertools
from scipy.stats import rankdata
from scipy.stats import false_discovery_control
m=pd.read_csv('batg21_metadata_bats.csv').set_index('Sample_ID')
o=pd.read_csv('batg21_otu_table.csv',index_col=0)
t=pd.read_csv('batg21_tax_table.csv',index_col=0)
assert set(m.index)==set(o.columns)
s=pd.read_csv('../prey_sonar_v1/species.csv',index_col=0)
nm=dict(EPFU='eptesicus_fuscus',LANO='lasionycteris_noctivagans',LACI='lasiurus_cinereus',MYLU='myotis_lucifugus',MYTH='myotis_thysanodes',MYEV='myotis_evotis',MYVO='myotis_volans')
b=pd.read_excel('batg21_PreyMetrics_BySpecies.xlsx',sheet_name=None)
l=pd.concat([x[['Accession','Mean Body Length (µm)','Mean Body Width (µm)']] for k,x in b.items() if k!='All'])
l.columns=['ASV','length','width'];l=l.groupby('ASV').median()/1000
x=t.join(l).query('Class=="Insecta"')
print(len(x),x.length.notna().sum(),len(m),len(t))
d=m[['Bat_Species','Site','Season','freq_kHz']].copy()
for tag in ['length','width']:
 v=x[tag].dropna()
 h=(o.loc[v.index,m.index].T>0).astype(float)
 d[tag]=np.exp((h@np.log(v))/h.sum(axis=1))
 if tag=='length':
  d['n']=h.sum(axis=1);d['total']=(o.loc[x.index,m.index].T>0).sum(axis=1)
  for cut in [6,10,15]:d['large'+str(cut)]=(h@(v>=cut).astype(float))/d.n
  d['p50']=h.mul(v,axis=1).where(h>0).median(axis=1)
d['log']=np.log(d.length)
z=d.groupby('Bat_Species').agg(n=('n','size'),valid=('length','count'),freq=('freq_kHz','first'),detections=('n','sum'),total=('total','sum'))
for y in ['length','width','large6','large10','large15','p50','log']:z[y]=d.groupby('Bat_Species')[y].mean()
z['key']=z.index.map(nm);z['atlas']=z.key.map(s.freq);z['mass']=z.key.map(s.mass)
z.to_csv('diet.csv');print(z.round(3).to_string())
out=[]
for tag,w in [('all',z),('noHoary',z.drop('LACI')),('Myotis',z[z.index.str.startswith('MY')])]:
 for col in ['atlas','freq']:
  a=rankdata(-w[col]);a-=a.mean();p=np.array(list(itertools.permutations(a)))
  for y in ['length','width','large6','large10','large15','p50','log']:
   v=rankdata(w[y]);v-=v.mean();r=a@v/(np.linalg.norm(a)*np.linalg.norm(v))
   out.append([tag,col,y,len(a),r,np.mean(abs(p@v)>=abs(a@v)-1e-8)])
a=pd.DataFrame(out,columns='set source response n rho p'.split());a['q']=false_discovery_control(a.p)
a.to_csv('diet_tests.csv',index=False)
print(a.query('response=="large10" or response=="length"').round(3))
