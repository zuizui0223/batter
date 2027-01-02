from comp_adjust import *
# Compare against equally thresholded concordant pairs using randomized heights.
rng=np.random.default_rng(20467);N=10000
rows=[];examples=[]
for name,h in [('pool',D),('all',allraw),('gedi',gd),('no_boundary',allraw[(allraw.ya>0)&(allraw.ya<1)&(allraw.yb>0)&(allraw.yb<1)])]:
 if name=="no_boundary":continue
 h=h.reset_index(drop=True)
 perm=np.zeros((N,len(h)),dtype=np.float32)
 interior=np.zeros_like(perm,dtype=bool)
 for block,v in h.groupby('block'):
  y=pd.concat([v.set_index('a').ya,v.set_index('b').yb]);y=y[~y.index.duplicated()]
  m=np.vstack([y.values,rng.permuted(np.tile(y.values,(N-1,1)),axis=1)])
  x1=m[:,y.index.get_indexer(v.a)];x2=m[:,y.index.get_indexer(v.b)]
  perm[:,v.index]=abs(x1-x2)
  interior[:,v.index]=(x1>0)&(x1<1)&(x2>0)&(x2<1)
 assert np.allclose(perm[0],h.gap)
 for cut in [.1,.05]:
  for a in [.25,.5,.75]:
   big=h[(h.dx>=a)&(h.dw>=a)]
   opp=big[big.opp==1];same=big[big.opp==0]
   if cut==.1 and a==.5:
    examples.append(opp.assign(subset=name))
   for test,q in [('opposing',opp),('aligned',same),('interior',opp)]+([('omit_'+f,opp[opp.forest!=f]) for f in sorted(opp.forest.unique())] if a==.5 and cut==.1 else []):
    if not len(q):continue
    ok=perm[:,q.index]<=cut+1.e-8
    if test=='interior':ok&=interior[:,q.index]
    count=ok.sum(1)
    rows.append([name,cut,a,test,q.forest.nunique(),len(q),q.pair.nunique(),count[0],count[1:].mean(),*np.quantile(count[1:],[.025,.975]),(count>=count[0]).mean()])
   if len(same) and len(opp):
    diff=(perm[:,opp.index]<=cut+1.e-8).mean(1)-(perm[:,same.index]<=cut+1.e-8).mean(1)
    rows.append([name,cut,a,'fraction_diff',big.forest.nunique(),len(big),big.pair.nunique(),diff[0],diff[1:].mean(),*np.quantile(diff[1:],[.025,.975]),(diff>=diff[0]-1e-10).mean()])
o=pd.DataFrame(rows,columns='sample gap_cut trait_cut test forests records pairs observed expected q025 q975 p_upper'.split())
o.to_csv('comp_tail.csv',index=False);pd.concat(examples).to_csv('comp_examples.csv',index=False)
print(o.query('gap_cut==.1 and trait_cut==.5').round(4).to_string(index=False))
# Restrict to blocks with BOTH large opposed and large aligned pairs.
rng=np.random.default_rng(8442)
rows=[];units=[]
for name,h in [('pool',D),('all',allraw),('gedi',gd),('no_boundary',allraw[(allraw.ya>0)&(allraw.ya<1)&(allraw.yb>0)&(allraw.yb<1)])]:
 for a in [.25,.5,.75]:
  q=h[h.untied&(h.dx>=a)&(h.dw>=a)]
  q=q[q.groupby('block').opp.transform('nunique')==2]
  if not len(q):continue
  stats=[]
  for block,v in q.groupby('block'):
   b=h[h.block==block]
   y=pd.concat([b.set_index('a').ya,b.set_index('b').yb]);y=y[~y.index.duplicated()]
   m=np.vstack([y.values,rng.permuted(np.tile(y.values,(N-1,1)),axis=1)])
   gap=abs(m[:,y.index.get_indexer(v.a)]-m[:,y.index.get_indexer(v.b)])
   opp=v.opp.values==1
   if a==.5:units.append([name,v.forest.iloc[0],block,len(v),opp.sum(),*(np.mean(gap[0,z]<=.10000000001) for z in [opp,~opp])])
   stats.append(np.stack([u[:,opp].mean(1)-u[:,~opp].mean(1) for u in [gap<=.1+1e-12,gap<=.05+1e-12,-gap]]))
  r=np.stack(stats)
  fs=q.groupby('block').forest.first()
  for j,key in enumerate(['within10','within5','gap_reduction']):
   s=np.mean([r[fs.values==f,j].mean(0) for f in fs.unique()],0)
   rows.append([name,a,key,fs.nunique(),len(fs),len(q),q.opp.sum(),s[0],s[1:].mean(),(s>=s[0]-1e-10).mean()])
pd.DataFrame(rows,columns='sample trait_cut metric forests blocks records opposed estimate expected p_upper'.split()).to_csv('comp_within.csv',index=False)
pd.DataFrame(units,columns='sample forest block records opposed close_opp close_aligned'.split()).to_csv('comp_units.csv',index=False)
