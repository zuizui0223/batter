import sys,pathlib,itertools
H=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent))
from common import *
def src(path):
 p=HERE/path
 return p if p.exists() else H/p.name
dz=pd.read_csv(HERE.parents[1]/'legacy/bandwidth_v2/inputs/dietz2004_digits.csv')
dz['k']=dz.taxon.str.lower().str.replace(' ','_').map(old)
dz['r']=(dz.d3_lo+dz.d3_hi)/(dz.d5_lo+dz.d5_hi)
digits=np.log(dz.dropna(subset=['r']).drop_duplicates('k').set_index('k').r)
T=SP[['lr','lb','mass']].copy()
T.lr=T.lr.fillna(T.index.to_series().map(digits))
E=100-pd.read_csv(src(pathlib.Path('macro/environment/environment.csv'))).set_index('f').tree
d=D[(D.landscape_id!='Greensboro')&~D.hdc&~D.panel_id.str.contains('A[+]:erasmy|A:Madre_Selva_2012')].copy()
d['lr']=d.taxon_key.map(T.lr)
d['O']=d.landscape_id.map(E)
cols=['lr','lb','mass']
rows=[]; audits=[]; scans=[]
def z(x):return (x-x.mean())/x.std()
def dm(x):return pd.get_dummies(x,dtype=float).values
def save(label,model,b,C,df,terms,info):
 for term,v in list(zip(terms,np.eye(len(b))))+[(terms[j]+' minus '+terms[j+1],np.eye(len(b))[j]-np.eye(len(b))[j+1]) for j,t in enumerate(terms) if t in ['digit','digit:open']]:
  m=v@b; se=np.sqrt(v@C@v); ci=tdist.ppf(.975,df)*se
  rows.append(dict(group=label,model=model,term=term,b=m,lo=m-ci,hi=m+ci,p=2*tdist.sf(abs(m/se),df),**info))
def fit(g,l,mode,omit=None):
 use=mode.startswith('env')
 a=g.dropna(subset=cols+(['O'] if use else [])).copy()
 a=a[a.groupby('panel_id').taxon_key.transform('size')>=3].sort_values(['panel_id','taxon_key'])
 if omit:a=a[a.landscape_id!=omit]
 s=a.drop_duplicates('taxon_key').set_index('taxon_key').sort_index()
 Z=s[cols].apply(z).loc[a.taxon_key].values
 S=dm(a.taxon_key); F=dm(a.landscape_id); P=dm(a.panel_id)
 nf=F.shape[1]; ns=len(s)
 info=dict(forests=nf,species=ns,records=len(a),corr=s.lr.corr(s.lb))
 Q=null_space(P.T).T
 r=a.groupby('panel_id').q
 y=((r.rank()-1)/(r.transform('size')-1)-.5).values
 X=Z; terms=['digit','narrow','mass']
 if mode=='guild':X=np.c_[Z,dm(a.guild.fillna('unknown'))[:,1:]];terms+=list(pd.get_dummies(a.guild.fillna('unknown')).columns[1:])
 if use:
  o=z(E.loc[sorted(a.landscape_id.unique())]).values
  X=np.c_[Z,Z*(F@o)[:,None]];terms+=[t+':open' for t in terms]
 if np.linalg.matrix_rank(Q@X)<X.shape[1]:return
 A=Q@S
 U=[A@cov_of(s.index)@A.T,A@A.T]
 for j in range(2):
  h=Q@(F*Z[:,j,None]);U.append(h@h.T)
 b,C=reml(Q@X,Q@y,U)
 if omit:return b
 save(l,mode,b,C,min(nf-1,ns-3),terms,info)
 if mode!='env':return
 for f in sorted(a.landscape_id.unique()):
  v=fit(g,l,mode,f)
  if v is not None:scans.append([l,f,*v])
 # Species and panel fixed effects: identify only from within-species contrasts
 B=null_space(np.c_[P,S].T).T
 L=np.array([B@(F*x[:,None]) for x in Z.T])
 if B.shape[0]<=3 or np.linalg.matrix_rank(L@o)<3:return
 from itertools import permutations
 O=np.array(list(permutations(o))) if nf<=7 else np.stack([o]+[rng.permutation(o) for _ in range(9999)])
 M=(L@O.T).transpose(2,1,0)
 inv=np.linalg.pinv(M)
 for target,u in [('within_rank',y),('within_q',a.q.values)]:
  vals=inv@(B@u);err=(B@u)-np.einsum('ijk,ik->ij',M,vals)
  se=np.sqrt((inv**2).sum(2)*(err**2).sum(1)[:,None]/(B.shape[0]-3))
  stat=np.abs(vals/se)
  for j,t in enumerate(terms[3:]):
   rows.append(dict(group=l,model=target,term=t,b=vals[0,j],p=(stat[:,j]>=stat[0,j]-1e-9).mean(),residual_df=B.shape[0]-3,repeated=int((a.groupby('taxon_key').landscape_id.nunique()>1).sum()),**info))
if __name__=='__main__':
 for l,g in [('capture',d[d.method=='capture']),('phyllo',d[(d.method=='capture')&(d.fam=='Phyllostomidae')]),('audio',d[(d.method=='acoustic')&(d.inv>=90)])]:
  for f,h in g.groupby('landscape_id'):
   a=h.dropna(subset=cols)
   audits.append([l,f,len(h),len(a),a.groupby('panel_id').size().max(),E.get(f)])
  for m in ['base','guild','env']:fit(g,l,m)
  fit(g[g.guild==('aerial' if l=='audio' else 'fruit')],l,'dominant_guild')
 pd.DataFrame(rows).to_csv(H/'effects.csv',index=False)
 pd.DataFrame(scans,columns=['group','omitted','digit','narrow','mass','digit_open','narrow_open','mass_open']).to_csv(H/'deletion.csv',index=False)
 pd.DataFrame(audits,columns=['group','forest','rows','complete','largest_complete_panel','open']).to_csv(H/'coverage.csv',index=False)

