exec(open('sizes.py').read().split('out=[]')[0])
out=[]
for kind,total in [('n','matched'),('mg','mg')]:
 for j in [12,15,18,20,25]:
  large=u[kind+str(j)];sm=u[total]-large
  def scarcity(q):return scale(-np.log(q/u.SPERIOD_D).groupby(u.cell).mean().values)
  a,b,d=scarcity(large),scale(-v.cover3.values),scarcity(sm)
  X=np.c_[np.ones(len(a)),a,d,b,scale(a*b),scale(d*b)]
  for mode,H in [('voice',np.broadcast_to(t.voice_low.values,m.shape)),('area',V)]:
   P=np.linalg.pinv(X);A=P[-2]-P[-1]
   Q=m.T@(A[:,None]*H);null=Q[np.arange(len(t)),perm].sum(1);mu=null.mean();stat=np.trace(Q)
   slopes=P@(m*H).sum(1)
   loo=[]
   for i in range(len(a)):
    f=np.arange(len(a))!=i;l=np.linalg.lstsq(X[f],(m*H).sum(1)[f],rcond=None)[0]
    loo.append(l[-2]-l[-1])
   out.append([kind,j,mode,len(perm),slopes[-2],slopes[-1],stat,mu,stat-mu,np.mean(abs(null-mu)>=abs(stat-mu)-1e-10),min(loo),max(loo),np.linalg.cond(X)])
w=pd.DataFrame(out,columns='unit cutoff mode permutations large small difference expected excess exact_p min_loo max_loo condition_number'.split())
w.to_csv('contrast.csv',index=False);print(w.query('cutoff==20').round(4).to_string(index=False))
