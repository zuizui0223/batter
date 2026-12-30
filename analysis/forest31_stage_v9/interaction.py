import numpy as np,pandas as pd,itertools
env=pd.read_csv('profiles.csv')
assert len(env)==30 and env.eligible.all()
EU=['Aargau','Bavarian','Thayatal'];NT=['Amana','BDFFP','Nouragues']
x=pd.read_csv('../forest31_stage_v7/expanded.csv')
eff=(x.count_upper/x.value_upper).groupby(x.forest).transform('median')
x['smooth']=(x.count_upper+.5)/(x.count_upper+.5+eff*(x.count_lower+.5))
x['n']=x.count_lower+x.count_upper
v=pd.read_csv('../forest31_stage_v7/congener_pairs.csv').query('threshold==0')
v=v[v.forest.isin(EU+NT)].copy()
for k in ['left','right']:
 v=v.merge(x[['forest','bat','smooth','n','digit3_over_digit5']].rename(columns={'bat':k,'smooth':'sm'+k,'n':'n'+k,'digit3_over_digit5':'digit'+k}),validate='m:1')
v['smooth']=abs(v.smleft-v.smright);v['finger']=abs(np.log(v.digitleft/v.digitright))
v['pair']=v.left+'|'+v.right
def repeated(d):return d[d.groupby('pair').forest.transform('size')>=2].reset_index(drop=True)
v=repeated(v);v.merge(env.query("support=='primary'")[['forest','mid','pgap_theta','rh_99']]).to_csv('matched_structure.csv',index=False)
print(v.groupby(['forest','genus']).size(),len(v),v.pair.nunique())
out=[]
def fit(d,panel,support='primary',response='upper_gap',ctrl=False,weight='equal_forest',trait='aspect_ratio_gap'):
 d=repeated(d.dropna(subset=[trait]))
 if len(d)<4:return
 blocks=[[a for a in g if a in set(d.forest)] for g in [EU,NT]]
 labels=sum(blocks,[])
 perms=[list(a+b) for a,b in itertools.product(*[itertools.permutations(g) for g in blocks])]
 E=env[env.support==support].set_index('forest').loc[labels]
 w=1/np.sqrt(d.groupby('forest').pair.transform('size').values) if weight=='equal_forest' else np.ones(len(d))
 C=pd.get_dummies(d[['pair','forest']],dtype=float).values*w[:,None]
 R=(np.eye(len(d))-C@np.linalg.pinv(C))*w[None,:]
 y=R@d[response].values
 if len(d)-np.linalg.matrix_rank(C)<2 or np.linalg.norm(y)<1e-8:return
 for var in ['mid','pgap_theta']:
  vals=[];slopes=[];joint=[]
  for perm in perms:
   e=E.loc[perm,var].to_numpy()[pd.Index(labels).get_indexer(d.forest)]
   a=R@(d[trait].values*e)
   b=y.copy()
   if panel=='joint':
    other='mid' if var=='pgap_theta' else 'pgap_theta'
    q=R@(d[trait].values*E.loc[perm,other].to_numpy()[pd.Index(labels).get_indexer(d.forest)])
    T=np.column_stack([a,q])
    joint.append(1-np.linalg.norm(y-T@np.linalg.pinv(T)@y)**2/(y@y))
    M=np.eye(len(d))-np.outer(q,q)/(q@q)
    a=M@a;b=M@b
   if ctrl:
    D=R@(d[['peak_frequency_khz_gap','mass_g_gap']].values*e[:,None])
    M=np.eye(len(d))-D@np.linalg.pinv(D);a=M@a;b=M@b
   if np.linalg.norm(a)<1e-10 or np.linalg.norm(b)<1e-10:vals.append(np.nan);slopes.append(np.nan);continue
   vals.append(a@b/(np.linalg.norm(a)*np.linalg.norm(b)));slopes.append(a@b/(a@a))
  if panel=='joint' and var=='mid':
   print('joint',support,joint[0],np.mean(np.array(joint)>=joint[0]-1e-10))
   joint_out.append([support,joint[0],np.mean(np.array(joint)>=joint[0]-1e-10)])
  vals=np.array(vals)
  out.append([panel,support,response,ctrl,weight,trait,var,len(d),d.pair.nunique(),len(labels),len(vals),vals[0],slopes[0],np.mean(abs(vals)>=abs(vals[0])-1e-10) if np.isfinite(vals).all() else np.nan])
joint_out=[]
for sup in env.support.unique():
 fit(v,'joint',sup)
 for panel,d in [('pool',v),('Myotis',v[v.genus=='myotis']),('tropics',v[v.forest.isin(NT)]),('balanced',v[v.groupby('pair').forest.transform('size')==3])]:
  fit(d,panel,sup)
pd.DataFrame(joint_out,columns=['support','partial_R2','p_exact']).to_csv('joint.csv',index=False)
for g in EU+NT:fit(v[v.forest!=g],'omit_'+g)
for k in ['peak_frequency_khz_gap','finger','mass_g_gap']:fit(v,'alternative',trait=k)
fit(v,'smooth',response='smooth');fit(v,'adjusted',ctrl=True);fit(v,'equal_rows',weight='equal_rows')
for n in [8,10,15,20]:fit(v[(v.nleft>=n)&(v.nright>=n)],'min_'+str(n))
for k in sorted(set(v.left)|set(v.right)):fit(v[(v.left!=k)&(v.right!=k)],'drop_'+k)
r=pd.DataFrame(out,columns='panel support response controls weighting trait environment records pairs forests permutations partial_r slope p_exact'.split())
r.to_csv('interaction.csv',index=False)
print(r.query("support=='primary' and not panel.str.startswith('drop_')",engine='python')[['panel','trait','environment','records','partial_r','slope','p_exact']].round(3).to_string(index=False))
