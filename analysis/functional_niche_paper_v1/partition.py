from common import *
out=[]
for group,m in [('core','pooled'),('core','capture'),('strict','pooled'),('alternate','pooled'),('phyllo','pooled')]:
 u=D[(D.group==('core' if group=='phyllo' else group))&(D.method==m)].copy()
 if group=='phyllo':u=u[u.family=='Phyllostomidae'].copy()
 u['allocation']=u.PH-u.MC
 u['size']=(u.mass/3+u.FA)/2;u['relative_mass']=u.mass/3-u.FA
 y=std(u[['plant_share','upper']].values);y=np.c_[y,y[:,0]-y[:,1]]
 names=['voice_low','voice_long','ratio','allocation','size','relative_mass']
 W=white(u);A=W@np.c_[controls(u,False),std(u[names].values)];Y=W@y
 df=len(u)-A.shape[1];b=np.linalg.lstsq(A,Y,rcond=None)[0];e=Y-A@b
 se=np.sqrt(np.diag(np.linalg.inv(A.T@A))[:,None]*(e**2).sum(0)/df)
 for j,k in enumerate(names,-6):
  for i,v in enumerate(['plant_share','upper','diet_minus_upper']):
   out.append([group,m,len(u),k,v,b[j,i],2*t.sf(abs(b[j,i]/se[j,i]),df)])
r=pd.DataFrame(out,columns='panel method n term outcome beta p'.split())
k=r.panel.eq('core')&r.method.eq('pooled')&r.outcome.eq('diet_minus_upper')
r.loc[k,'q']=bh(r.loc[k,'p']);r.to_csv('partition.csv',index=False);print(r.head(18).round(4))
