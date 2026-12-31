from analyze import *
from scipy.linalg import null_space
from scipy.stats import t
tr=np.load('../gleaner_traits_v1/trees.npz');keys=pd.Index(tr['keys']);C=tr['C'];C=(C/C[:,0,0][:,None,None]).mean(0)
out=[]
def fit(mode,source,label='main',omit=''):
 v=p.merge(diet[diet.panel==mode],on='bat',validate='many_to_one').merge(f[[source]],left_on='forest',right_index=True)
 v=v.dropna(subset=[source]);v=v[v.forest!=omit]
 if label=='support3':v=v[v['size']>=3]
 if label=='n10':v=v[v.n>=10]
 while len(v):
  n=len(v);v=v[(v.groupby('forest').bat.transform('size')>1)&(v.groupby('bat').bat.transform('size')>1)]
  if len(v)==n:break
 if len(v)<14:return
 v=v.sort_values(['forest','bat']);v['short']=-np.log(v.distance);nm=['short','ratio','mass','y']
 u=v.drop_duplicates('bat')[nm];S=((v[nm]-u.mean())/u.std(ddof=0)).values
 S=np.c_[S,S[:,0]*S[:,1]]
 Z=pd.get_dummies(v.bat,dtype=float)
 H=null_space(np.c_[Z,pd.get_dummies(v.forest,dtype=float)].T).T
 K=.5*np.eye(Z.shape[1])+.5*C[np.ix_(keys.get_indexer(Z.columns),keys.get_indexer(Z.columns))]
 a=v.drop_duplicates('forest').set_index('forest')[['op',source]]
 x=((a-a.mean())/a.std(ddof=0)).loc[v.forest].values
 A=np.column_stack([H@(S*z[:,None]) for z in x.T])
 V=np.eye(len(H))
 for z in x.T:
  R=H@(Z.values*z[:,None]);V+=.5*R@K@R.T
 W=np.linalg.inv(np.linalg.cholesky(V));B=W@A;y=W@H@v.upper_share.values
 df=len(y)-np.linalg.matrix_rank(B)
 if df<3 or np.linalg.matrix_rank(B)<B.shape[1]:return
 P=np.linalg.pinv(B);b=P@y;se=np.linalg.norm(P,axis=1)*np.linalg.norm(y-B@b)/np.sqrt(df)
 for j,k in enumerate(['short','ratio','mass','diet','combo']*2):
  out.append([label,omit,source,mode,len(a),len(u),len(v),df,'op' if j<5 else 'supply',k,b[j],2*t.sf(abs(b[j]/se[j]),df)])
for mode in ['GIFT','Tallo','guild4']:
 for source in ['reg15','reg5','count']:
  for label in ['main','support3','n10']:fit(mode,source,label)
  for site in f.index:fit(mode,source,'drop',site)
q=pd.DataFrame(out,columns='case omit resource diet forests species rows df environment trait beta nominal_p'.split())
q.to_csv('mechanism.csv',index=False)
print(q.query('case=="main" and trait in ["combo","diet"]').round(3).to_string(index=False))
