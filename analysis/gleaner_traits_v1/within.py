from prepare import *
from scipy.linalg import block_diag,helmert
from scipy.stats import f
z=pd.read_csv('membership.csv')
v=x.merge(z[z.panel=='matched'][['site','species']],left_on=['site','bat'],right_on=['site','species'],validate='one_to_one')
v=v.sort_values(['site','g','bat'])
terms=['low','long','width','hand']
U=v.drop_duplicates('bat')
print(U[['mass']+terms].corr().round(2))
out=[]
for g in ['both','A','G']:
 d=v if g=='both' else v[v.g==g]
 H=block_diag(*[helmert(len(i)) for _,i in d.groupby(['site','g'],sort=True)])
 Z=H@np.eye(len(keys))[keys.get_indexer(d.bat)]
 V=.5*np.eye(len(H))+.5*Z@(.5*np.eye(len(keys))+.5*C.mean(0))@Z.T
 W=np.linalg.inv(np.linalg.cholesky(V))@H
 y=W@d.upper_share.values
 names=['mass']+terms
 X=W@((d[names]-U[names].mean())/U[names].std(ddof=0)).values
 def loss(cols):
  B=X[:,cols];return np.sum((y-B@np.linalg.lstsq(B,y,rcond=None)[0])**2)
 assert np.linalg.matrix_rank(X)==5
 df=len(y)-5;full=loss(range(5));base=loss([0])
 for term,cols in [('sonar',[0,4]),('hand',[0,1,2,3]),('combined',[0])]:
  R=loss(cols);q=5-len(cols)
  out.append([g,len(d),d.bat.nunique(),np.linalg.matrix_rank(Z)-5,term,(R-full)/base,f.sf((R/full-1)*df/q,q,df)])
t=pd.DataFrame(out,columns='guild records species remaining_species_contrasts block unique p'.split());print(t)
t.to_csv('within.csv',index=False)
assert len(v)==52 and len(U)==29 and v.site.nunique()==7 and len(r[r.g=='G'])==14
