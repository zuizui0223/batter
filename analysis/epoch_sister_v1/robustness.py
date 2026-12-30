from run import *
out=[];sisters=[]
for tag in ['capture','fruit','acoustic','sound']:
 for j in range(20):
  for adj in ['full','mass']:
   L,z,Z=inputs(tag,j,adj);n=len(z)
   for t,x in pairs(tag):
    Y=np.column_stack([Z[t],Z[x]])
    T=np.r_[np.zeros(n),L[:,2]];v=T*0;D=np.vstack([Y,np.zeros((n-1,2))])
    rows=[]
    for i,(l,r,h,_) in enumerate(L,n):
     l,r=int(l),int(r);a=h-T[l]+v[l];b=h-T[r]+v[r]
     v[i]=a*b/(a+b);D[i]=(b*D[l]+a*D[r])/(a+b)
     term=max(l,r)<n
     same=term and z.index[l].split('_')[0]==z.index[r].split('_')[0]
     q,w=D[l]-D[r]
     rows.append([h,term,same,q,w,np.sqrt(a+b)])
     if same and tag!='sound':sisters.append([tag,j,adj,z.index[l],z.index[r],h,q,w])
    R=np.array(rows)
    for group,index in [('old',R[:,0]>=10),('recent',R[:,0]<10),('tip',R[:,1]==1),('genus',R[:,2]==1)]:
     q,w,scale=R[index,3:].T
     def cor(a,b):return a@b/(np.linalg.norm(a)*np.linalg.norm(b))
     if len(q)<3:continue
     a=q/scale;b=w/scale
     loo=(a@b-a*b)/np.sqrt((a@a-a*a)*(b@b-b*b))
     out.append([tag,j,adj,t,x,group,len(q),cor(a,b),cor(q,w),np.mean(q*w>0),min(loo),max(loo)])
pd.DataFrame(sisters,columns='tag tree adj sp1 sp2 age dt dn'.split()).to_csv('genus_pairs.csv',index=False)
s=pd.DataFrame(out,columns='tag tree adj trait niche group n pic raw signs looMin looMax'.split())
s.to_csv('robust.csv',index=False)
g=s.groupby(['tag','adj','trait','niche','group']).median().drop(columns='tree')
g.to_csv('robust_summary.csv')
print(g.loc[['capture','fruit']].round(2).to_string())
