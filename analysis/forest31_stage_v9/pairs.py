import numpy as np,pandas as pd,itertools
x=pd.read_csv('../forest31_stage_v7/expanded.csv')
x['n']=x.count_lower+x.count_upper
eff=(x.count_upper/x.value_upper).groupby(x.forest).transform('median')
x['smooth']=(x.count_upper+.5)/(x.count_upper+.5+eff*(x.count_lower+.5))
focal=['Aargau','Thayatal'];trop=['Amana','BDFFP','Nouragues']
panels=[('Myotis',focal,True),('EU',focal,False),('EU3',focal+['Bavarian'],False),('Neotropics',trop,False)]
res=[];rows=[]
for name,forests,genus in panels:
 u=x[x.forest.isin(forests)]
 if genus:u=u[u.bat.str.startswith('myotis_')]
 s=sorted(u.groupby('bat').size().loc[lambda v:v==len(forests)].index)
 i,j=np.triu_indices(len(s),1);perm=np.array(list(itertools.permutations(range(len(s)))))
 def gap(a):return abs(a[...,i]-a[...,j])
 def corr(a,b):
  a=a-a.mean();b=b-b.mean(axis=-1,keepdims=True)
  return (b@a)/(np.linalg.norm(a)*np.linalg.norm(b,axis=-1))
 def vals(f,c):return u[u.forest==f].set_index('bat').loc[s,c].to_numpy()
 for a,b in itertools.combinations(forests,2):
  for m in ['upper_share','smooth']:
   ga=gap(vals(a,m));gb=gap(vals(b,m));y=gb-ga
   z=pd.DataFrame(dict(panel=name,A=a,B=b,metric=m,left=np.array(s)[i],right=np.array(s)[j],gapA=ga,gapB=gb,delta=y))
   for col in ['aspect_ratio','peak_frequency_khz','mass_g','digit3_over_digit5']:
    t=np.log(vals(a,col))
    if not np.isfinite(t).all():continue
    z[col]=gap(t)
    r=corr(y,gap(t[perm]))
    res.append([name,a,b,m,col,len(s),len(y),corr(ga,gap(t)),corr(gb,gap(t)),r[0],np.mean(abs(r)>=abs(r[0])-1e-10)])
   rows.append(z)
pd.concat(rows).to_csv('dyads.csv',index=False)
r=pd.DataFrame(res,columns='panel A B metric trait bats pairs rA rB delta_r p_two_sided'.split())
r.to_csv('comparisons.csv',index=False)
assert abs(r.iloc[0].delta_r-.87016871186)<1e-8
print(r.query("metric=='upper_share' and trait=='aspect_ratio'").round(3).to_string(index=False))
