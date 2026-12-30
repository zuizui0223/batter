from run import *
rows=[];nodes=[];tips=[]
for tag in ['sound','fruit','capture','acoustic']:
 for j in range(20):
  L,z,Z=inputs(tag,j);n=len(z);names=list(dict.fromkeys(k for pair in pairs(tag) for k in pair))
  T=np.r_[np.zeros(n),L[:,2]];u=np.zeros_like(T)
  D=np.zeros((len(T),len(names)));D[:n]=np.column_stack([Z[k] for k in names])
  pic=np.zeros_like(D);same=[];terminal=[]
  for i,(l,r,t,_) in enumerate(L,n):
   l=int(l);r=int(r);a=t-T[l]+u[l];b=t-T[r]+u[r]
   assert a+b>0
   D[i]=(b*D[l]+a*D[r])/(a+b);u[i]=a*b/(a+b)
   pic[i]=(D[l]-D[r])/np.sqrt(a+b)
   if max(l,r)<n:
    terminal.append(i)
    if z.index[l].split('_')[0]==z.index[r].split('_')[0]:same.append(i)
  anc=D.copy()
  for i in range(len(T)-1,n-1,-1):
   for k in L[i-n,:2].astype(int):
    if u[k]>0:anc[k]=D[k]+u[k]/(T[i]-T[k]+u[k])*(anc[i]-D[k])
  for i in range(n,len(T)):
   nodes.append(dict(tag=tag,tree=j,id=i,left=int(L[i-n,0]),right=int(L[i-n,1]),age=T[i],**dict(zip(names,anc[i])),**dict(zip(['pic_'+k for k in names],pic[i]))))
  if j==0:tips.extend(dict(tag=tag,id=i,species=k) for i,k in enumerate(z.index))
  for trait,x in pairs(tag):
   for label,idx in [('old',np.where(T>=10)[0]),('recent',np.where((T>0)&(T<10))[0]),('tip',terminal),('genus',same),('deep20',np.where(T>=20)[0]),('young5',np.where((T>0)&(T<5))[0])]:
    a,b=pic[idx,names.index(trait)],pic[idx,names.index(x)]
    corr=lambda a,b:a@b/(np.linalg.norm(a)*np.linalg.norm(b))
    val=corr(a,b) if len(a)>=3 else np.nan
    signs=np.mean(a*b>0) if len(a) else np.nan
    rows.append([tag,j,trait,x,label,len(a),val,signs])
pd.DataFrame(nodes).to_csv('ancestry.csv.gz',index=False,float_format='%.7g')
pd.DataFrame(tips).to_csv('tips.csv',index=False)
p=pd.DataFrame(rows,columns='tag tree trait niche group n r same_sign'.split())
p.to_csv('contrasts.csv',index=False)
s=p.groupby(['tag','trait','niche','group']).agg(count=('n','median'),r=('r','median'),lo=('r','min'),hi=('r','max'),same=('same_sign','median')).reset_index()
s.to_csv('sisters.csv',index=False)
print(s.pivot(index=['tag','trait','niche'],columns='group',values=['count','r']).round(2).to_string())
