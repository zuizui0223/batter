from common import *
rows=[];glob=[];sl=[]
core=D.query("group=='core' and method=='pooled'").copy()
assert len(core)==48
def analyze(u,label,lam=.5,fam=False):
 u=u.copy();u['open']=-u.trees;u['allocation']=u.PH-u.MC
 names=['dry','open','plant_share','upper']
 v=['mass','FA','voice_low','voice_long','ratio','allocation']
 W=white(u,lam);B=W@controls(u,fam);Y=W@std(u[names].values)
 Z=std(u[v].values);M,S,L=np.split(Z,3,axis=1)
 H=W@np.einsum('ij,ik->ijk',S,L).reshape(len(u),4)
 X=np.c_[B,W@Z];df=len(u)-X.shape[1];assert np.linalg.matrix_rank(X)==X.shape[1]
 denom=rss(B,Y);err=rss(X,Y)
 coef=np.linalg.lstsq(X,Y,rcond=None)[0][-6:]
 se=np.sqrt(np.diag(np.linalg.inv(X.T@X))[-6:,None]*err/df)
 for j,key in enumerate(v):
  for i,y in enumerate(names):sl.append([label,key,y,coef[j,i],se[j,i],2*t.sf(abs(coef[j,i]/se[j,i]),df)])
 for block,A in [('size',W@M),('sonar',W@S),('wing',W@L),('interaction',H),('all',W@Z)]:
  R={'size':np.c_[B,W@S,W@L],'sonar':np.c_[B,W@M,W@L],'wing':np.c_[B,W@M,W@S],'interaction':X,'all':B}[block]
  F=np.c_[R,A];k=A.shape[1];df2=len(u)-F.shape[1]
  assert np.linalg.matrix_rank(F)==F.shape[1]
  e0=rss(R,Y);e1=rss(F,Y);p=f.sf((e0/e1-1)*df2/k,k,df2)
  glob.append([label,len(u),block,*randomtest(R,A,Y)])
  for i,y in enumerate(names):rows.append([label,len(u),block,y,(e0[i]-e1[i])/denom[i],1-e1[i]/e0[i],p[i]])
for group,method in [('core','pooled'),('core','capture'),('strict','pooled'),('alternate','pooled')]:
 analyze(D[(D.group==group)&(D.method==method)],group if method=='pooled' else method)
analyze(core,'family',fam=True);analyze(core,'lambda95',.95);analyze(core,'lambda0',0);analyze(core[core.family=='Phyllostomidae'],'phyllo')
g=pd.DataFrame(glob,columns='panel n block mean_partial p'.split())
a=pd.DataFrame(rows,columns='panel n block axis unique partial p'.split())
s=pd.DataFrame(sl,columns='panel term axis beta se p'.split())
for z,name in [(a,'axes'),(g,'global'),(s,'slopes')]:
 k=z.panel.eq('core')
 if name!='slopes':k &= z.block.ne('all')
 z.loc[k,'q']=bh(z.loc[k,'p']);z.to_csv(name+'.csv',index=False)
 print(z[z.panel.eq('core')].round(4).to_string(index=False))
