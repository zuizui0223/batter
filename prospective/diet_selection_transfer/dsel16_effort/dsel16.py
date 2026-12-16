import pandas as pd,numpy as np,zipfile,sys,hashlib
assert hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest()=='d4285cb9bdc3643d057e5a0214aa47ec52b9e741df8a84e4e13bde1bd1744c86'
z=zipfile.ZipFile(sys.argv[1])
def read(f,sep=',',**kw):
 return pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/'+f))),sep=sep,keep_default_na=False,**kw)
meta=read('community_matrix_metadata.csv')
m=read('guano_MT_comm_matrix.csv',index_col=0)
tax=read('taxonomy_crosswalk.tsv','\t').set_index('Species_Name').loc[m.columns]
from itertools import permutations
assert m.index.is_unique and set(m.index)==set(meta.Sample_ID) and m.isin([0,1]).all().all()
meta=meta.set_index('Sample_ID').loc[m.index]
meta['r']=meta.Sampling_round
meta['c']=meta.Colony
M=meta[meta.Type=='Malaise']
G=meta[(meta.Type=='Guano')&(meta.Guano_Type=='EP')&(meta.c!='WI')]
assert len(M)==370 and len(G)==165
night=M[M.Time_of_Day.isin(['Night','Evening'])]
assert len(night)==185
K=['c','r']
eff=night.groupby(K).Time.agg(['size','nunique'])
eff.to_csv('effort16.tsv',sep='\t')
ok=eff[eff['nunique']==6].index
def valid(d):return d[d.set_index(K).index.isin(ok)]
G,N=valid(G),valid(night)
assert (len(G),len(N),len(ok))==(155,180,17)
assert N.groupby(K+['Site']).Time.nunique().eq(6).all()

from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)

tax['Family']=tax.Family.replace('','unassigned_Hymenoptera')
tax['Label']=tax.index
ng,nn=G.groupby(K).size().loc[ok],N.groupby(K).size().loc[ok]
days=valid(M[M.Time_of_Day.isin(['Morning','Afternoon'])])
from itertools import product,combinations
from scipy.special import expit
cs,rs=map(np.array,zip(*ok))
def agg(w,d):
 return w.loc[d.index].groupby([d.c,d.r]).sum().loc[ok].values
Y=(agg(m,G)>0).astype(int)
def features(d):
 out=[]
 for k in ['Order','Family','Genus','Label']:
  key=tax[k]
  w=m.T.groupby(key).max().T.loc[:,key]
  out.append(np.sqrt(agg(w,d)/d.groupby(K).size().loc[ok].values[:,None]))
 return np.stack(out,-1)
X=features(N)
assert np.allclose(X[:,:,-1]**2,agg(m,N)/nn.values[:,None])
def center(x):
 reg=np.stack([x[rs==r].mean(0) for r in rs])
 return reg,x-reg
R,D=center(X)
O=np.stack([X[(rs==r)&(cs!=c)].mean(0) for c,r in ok])
day=center(features(days))[1]
H=np.zeros((*Y.shape,3))
P=np.zeros_like(D)
known=np.zeros_like(Y,bool)
for i,(c,r) in enumerate(ok):
 past=rs<r
 local=past&(cs==c)
 if past.any():
  H[i,:,0]=Y[past].mean(0)
  H[i,:,1]=Y[local].mean(0)
  P[i]=D[local].mean(0)
 H[i,:,2]=ng.iloc[i]/10
 known[i]=(Y[past].sum(0)+X[rs<=r,:,-1].sum(0))>0
def save(rows,name):
 a=pd.DataFrame(rows)
 a.to_csv(name+'16.tsv',sep='\t',index=False)
 return a
sites=N.groupby('Site').c.first().to_dict()
assert N.groupby('Site').c.nunique().max()==1
assert N.groupby(['Site','r']).size().eq(6).all()
assert N.groupby(['Site','r']).Time.apply(lambda x:set(x)==set(N.Time)).all()
F={}
for k in ['Order','Family','Genus','Label']:
 key=tax[k]
 w=m.loc[N.index].T.groupby(key).max().T.loc[:,key]
 for sr,v in w.groupby([N.Site,N.r]):
  F.setdefault(sr,[]).append(v.values.mean(0))
F={sr:np.stack(v,-1) for sr,v in F.items()}
def available(c,r):return [s for s in sites if sites[s]==c and (s,r) in F]
for i,(c,r) in enumerate(ok):
 assert np.allclose(X[i]**2,np.mean([F[s,r] for s in available(c,r)],axis=0))
# Equal numbers of bottles and identical time bins across sites.
sync=[]
for s,t in combinations(sites,2):
 rounds=[r for r in range(2,8) if (s,r) in F and (t,r) in F]
 for r,j in product(rounds,repeat=2):
  a=F[s,r][:,-1]>0;b=F[t,j][:,-1]>0
  sync.append(dict(s=s,t=t,c1=sites[s],c2=sites[t],r=r,j=j,intersection=(a&b).sum(),union=(a|b).sum(),J=(a&b).sum()/(a|b).sum()))
u=save(sync,'overlap')
diff=[]
for k,q in u.groupby(['s','t','c1','c2']):
 same=q[q.r==q.j].J.mean();other=q[q.r!=q.j].J.mean()
 diff.append(dict(zip(['s','t','c1','c2'],k),n=q.r.nunique(),same=same,other=other,delta=same-other,adjacent=q[(q.r-q.j).abs()==1].J.mean()))
v=save(diff,'sync')
print(v.round(4).to_string(index=False))
print(v.groupby(v.c1==v.c2)[['same','other','delta','adjacent']].mean())
rows=[]
for r in [5,6,7]:
 train=(rs>=3)&(rs<r)
 for rank,sl in [('label',slice(-1,None)),('four',slice(None))]:
  for setup,Z in [('local',X),('regional',R)]:
   A=np.concatenate([H,Z[:,:,sl]],axis=2)
   clf=LogisticRegression(C=1,tol=1e-9,max_iter=500).fit(A[train].reshape(-1,A.shape[-1]),Y[train].ravel())
   assert clf.n_iter_[0]<500
   for i in np.flatnonzero(rs==r):
    c=cs[i];L=available(c,r)
    def evaluate(strategy,s,t=None,j=None,weight=1.):
     f=F[s,r] if t is None else (F[s,r]+F[t,j])/2
     eta=clf.decision_function(np.concatenate([H[i],np.sqrt(f[:,sl])],axis=1))
     rows.append(dict(rank=rank,setup=setup,colony=c,round=r,strategy=strategy,anchor=s,added=t,added_round=j,weight=weight,loss=np.logaddexp(0,(1-2*Y[i])*eta).mean(),brier=np.mean((expit(eta)-Y[i])**2),hits=((f[:,-1]>0)&(Y[i]>0)).sum(),positive=Y[i].sum()))
    for s in L:evaluate('single',s)
    if len(L)==2:evaluate('within',*L,r)
    others=[b for b in sorted(set(cs)) if b!=c and available(b,r)]
    for b in others:
     for s,t in product(L,available(b,r)):
      w=1/len(available(b,r))
      evaluate('mixed',s,t,r,w)
      if (t,r-1) in F:
       n=sum((x,r-1) in F for x in available(b,r))
       evaluate('matched',s,t,r,1/n)
       evaluate('lag',s,t,r-1,1/n)
d=save(rows,'predictions')
keys=['rank','setup','colony','round','strategy']
vals=['loss','brier','hits']
d[vals]=d[vals].mul(d.weight,axis=0)
z=d.groupby(keys)[vals].sum().div(d.groupby(keys).weight.sum(),axis=0).reset_index()
save(z,'scores')
out=[]
for (rank,setup),a in z.groupby(['rank','setup']):
 for base,alt in [('single','within'),('within','mixed'),('single','mixed'),('lag','matched')]:
  w=a.pivot(index=['colony','round'],columns='strategy',values=vals).dropna(subset=[('loss',base),('loss',alt)])
  for omit in [0,5,6,7]:
   x=w[w.index.get_level_values(1)!=omit]
   v=x.groupby(level=0).mean().mean()
   out.append(dict(rank=rank,setup=setup,base=base,alt=alt,omit=omit,n=len(x),wins=(x.loss[base]>x.loss[alt]).sum(),gain=100*(1-v.loss[alt]/v.loss[base]),equal_gain=100*(1-x.loss[alt].mean()/x.loss[base].mean()),brier_gain=100*(1-v.brier[alt]/v.brier[base]),extra_hits=v.hits[alt]-v.hits[base]))
g=save(out,'gains')
print(g.query("omit==0 or (base=='within' and setup=='local')").round(4).to_string(index=False))
# Match both calendar margins within each adjacent pair of rounds.
def contrasts(a,idx):
 rows=[]
 for k,b in a.groupby(idx):
  mat=b.pivot(index='r',columns='j',values='J')
  assert mat.notna().all().all()
  for r,j in combinations(mat.index,2):
   rows.append(dict(zip(idx,k),r=r,j=j,gap=j-r,sync=(mat.loc[r,r]+mat.loc[j,j])/2,shift=(mat.loc[r,j]+mat.loc[j,r])/2))
 return pd.DataFrame(rows)
contr=save(contrasts(u,['s','t','c1','c2']),'contrast')
for gap in [1,2,3,4,5]:
 b=contr[(contr.c1!=contr.c2)&(contr.gap==gap)].groupby(['s','t'])[['sync','shift']].mean()
 print(gap,len(b),b.mean().values,sum(b['sync']>b['shift']))
# Compare remote trap to guano at the same focal colony across dates.
cross=[]
for c in sorted(set(cs)):
 for t in sites:
  rounds=[r for r in range(2,8) if (c,r) in ok and (t,r) in F]
  for r,j in product(rounds,repeat=2):
   a=Y[ok.get_loc((c,r))].astype(bool);b=F[t,j][:,-1]>0
   cross.append(dict(c=c,t=t,r=r,j=j,J=(a&b).sum()/(a|b).sum()))
all_cross=save(cross,"all_guano")
h=all_cross[all_cross.c!=all_cross.t.map(sites)]
local_h=all_cross[all_cross.c==all_cross.t.map(sites)]
save(contrasts(local_h,["c","t"]),"local_contrast")
q=save(contrasts(h,['c','t']),'guano_contrast')
for gap in [0,1,2,3]:
 w=q[q.gap>=1 if gap==0 else q.gap==gap].groupby(['c','t'])[['sync','shift']].mean()
 print('guano',gap,len(w),w.mean().values,sum(w['sync']>w['shift']))
# Complete 3-colony subpanel across rounds 2-6
from itertools import permutations
panel={c:[s for s in sites if sites[s]==c and all((s,r) in F for r in range(2,7))] for c in sorted(set(cs))}
print(panel)
assert all(len(x)==1 for x in panel.values())
tables=[]
for ss,tt in combinations([x[0] for x in panel.values()],2):
 s,t=sorted([ss,tt])
 tab=u[(u.s==s)&(u.t==t)].pivot(index='r',columns='j',values='J').values
 tables.append(tab if ss==s else tab.T)
def align(perms,kind):
 rows=[]
 for p,q in product(perms,repeat=2):
  inds=[np.arange(5),np.array(p),np.array(q)]
  score=np.mean([tab[i,j].mean() for tab,(i,j) in zip(tables,combinations(inds,2))])
  rows.append(dict(kind=kind,p=''.join(map(str,p)),q=''.join(map(str,q)),score=score))
 print(kind,rows[0],sum(a['score']>=rows[0]['score']-1e-12 for a in rows),len(rows))
 return rows
save(align([tuple(np.roll(range(5),k)) for k in range(5)],'cycle')+align(list(permutations(range(5))),'shuffle'),'alignment')
