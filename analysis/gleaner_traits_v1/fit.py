from prepare import *
from scipy.linalg import helmert,block_diag
from scipy.stats import t as student,false_discovery_control
res=[];out=[];ind=[];blocks=[];test=[];used=[]
def run(v,label,traits,minimum=2,tree=-1,rho=.5,lam=.5,raw=False):
 v=v[v.tree].dropna(subset=traits+['mass']).copy()
 z=v.groupby(['site','g']).size().unstack(fill_value=0).reindex(columns=['A','G'],fill_value=0)
 v=v[v.site.isin(z.index[z.min(axis=1)>=minimum])].sort_values(['site','g','bat'])
 if len(v)==0:return
 H=block_diag(*[helmert(len(i)) for _,i in v.groupby('site')])
 y=H@(v.count_upper/(v.count_upper+v.count_lower) if raw else v.upper_share).values
 Z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
 T=C.mean(0) if tree<0 else C[tree]
 V=(1-rho)*np.eye(len(y))+rho*Z@((1-lam)*np.eye(len(keys))+lam*T)@Z.T
 W=np.linalg.inv(np.linalg.cholesky(V));Y=W@y
 nm=['mass']+traits
 U=v.drop_duplicates('bat')[nm]
 X=W@H@np.c_[v.g.eq('G').to_numpy(float),((v[nm]-U.mean())/U.std(ddof=0)).values]
 if np.linalg.matrix_rank(X)<X.shape[1] or len(y)<=len(nm)+1:return
 df=len(y)-X.shape[1];P=np.linalg.pinv(X);b=P@Y;rss=np.sum((Y-X@b)**2);se=np.sqrt(np.diag(P@P.T)*rss/df)
 def loss(cols):
  q=X[:,cols];return np.sum((Y-q@np.linalg.lstsq(q,Y,rcond=None)[0])**2)
 def fit(cols):
  q=X[:,cols];return np.linalg.lstsq(q,Y,rcond=None)[0][0]
 base=fit([0,1]);quantity=[label,v.forest.nunique(),len(v),v.bat.nunique(),v[v.g=='G'].bat.nunique(),df]
 out.append(quantity+[base,b[0],np.linalg.cond(X),','.join(v.site.unique())])
 for j,h in enumerate(['G_minus_A']+nm):
  ix=[k for k in range(len(b)) if k!=j]
  lo,hi=b[j]+np.array([-1,1])*se[j]*student.ppf(.975,df)
  res.append(quantity+[h,b[j],lo,hi,2*student.sf(abs(b[j]/se[j]),df),(loss(ix)-rss)/loss([0,1]),fit([0,1,j]) if j>=2 else np.nan])
 from scipy.stats import f
 for label2,collect in [('calls',['low','long','width']),('digits',['hand','alloc']),('combined',traits)]:
  drop=[j+1 for j,key in enumerate(nm) if key in collect]
  if not drop:continue
  idx=[k for k in range(len(b)) if k not in drop]
  D=loss(idx)
  blocks.append([label,label2,len(drop),(D-rss)/loss([0,1]),f.sf((D/rss-1)*df/len(drop),len(drop),df),fit(idx)])
 if label=='matched':
  for term in ['G']+nm:
   j=(['G']+nm).index(term)
   q=X[:,[0,1]] if j>1 else X[:,[0]]
   coef=np.linalg.lstsq(q,X[:,j],rcond=None)[0][0]
   ind.append([label,term,b[j],coef,b[j]*coef])
  assert np.isclose(sum(z[-1] for z in ind if z[1]!='mass'),base)

 # Is the association common to both guilds?
 Q=W@H@((v[traits]-U[traits].mean()).values*v.g.eq('G').values[:,None])
 B=np.c_[X,Q];df2=len(Y)-B.shape[1]
 if traits and np.linalg.matrix_rank(B)==B.shape[1] and df2>0:
  from scipy.stats import f
  r2=np.sum((Y-B@np.linalg.lstsq(B,Y,rcond=None)[0])**2)
  test.append([label,len(traits),df2,f.sf((rss/r2-1)*df2/len(traits),len(traits),df2)])
 if label in ['matched','acoustic','segments','legacy','total','before','mass_all']:
  used.extend([[label,*i] for i in v[['site','bat','g','upper_share']].values])
a=x[~x.legacy].copy();st=['low','long','width'];all4=st+['hand']
run(a,'matched',all4)
run(a,'frequency',['low','hand'])
run(a,'duration',['long','hand'])
run(a,'bandwidth',['width','hand'])
run(a,'calls_2',['low','long'])
run(a.dropna(subset=all4),'baseline',[])
v=a.copy();v.loc[v.bat=='lophostoma_silvicola','width']=np.log(25.5);run(v,'alt_harmonic',all4)
run(a,'mass_all',[])
run(a,'total',['low','long','hand'])
run(a,'acoustic',st)
run(a.dropna(subset=['call_bandwidth_khz']),'before',all4)
run(a,'segments',all4+['alloc'])
run(a,'segments2',['low','long','hand','alloc'])
run(a,'forearm',all4+['fa'])
run(x,'legacy',all4)
run(x[x.bat!='pteronotus_parnellii'],'tonatia',all4)
run(a,'singletons',all4,minimum=1)
run(a[a.diet_invertebrate_pct>=90],'strict',all4)
run(a[a.n>=10],'n10',all4)
run(a,'raw',all4,raw=True)
for m in ['capture','acoustic']:run(a[a.method==m],m+'_only',all4)
v=a.copy()
for name,k in [('hand','cacchi'),('low','euro_low'),('long','euro_long'),('width','euro_width')]:v[name]=v[k].fillna(v[name])
run(v,'euro_override',all4)
for j in range(20):run(a,'tree'+str(j),all4,tree=j)
for rho,lam in [(.2,.5),(.8,.5),(.5,0),(.5,.95)]:run(a,'rho'+str(rho)+'lambda'+str(lam),all4,rho=rho,lam=lam)
for i in sorted(set(k[1] for k in used if k[0]=='matched')):run(a[a.site!=i],'drop_'+i,all4)
for i in sorted(set(k[2] for k in used if k[0]=='matched')):run(a[a.bat!=i],'sp_'+i,all4)
head='panel forests records species gleaners df '
b=pd.DataFrame(res,columns=(head+'term beta lo hi p unique single_gap').split())
j=b.panel.eq('matched')&b.term.isin(all4);b.loc[j,'q']=false_discovery_control(b.loc[j,'p'])
b.to_csv('effects.csv',index=False)
o=pd.DataFrame(out,columns=(head+'base gap condition sites').split())
o.to_csv('panels.csv',index=False)
pd.DataFrame(test,columns='panel numerator denominator p'.split()).to_csv('interaction.csv',index=False)
pd.DataFrame(used,columns='panel site species guild upper'.split()).to_csv('membership.csv',index=False)
print(o.iloc[:16,:-1].round(3).to_string(index=False));print(b[b.panel.isin(['matched','segments','acoustic'])].round(4).to_string(index=False))
for k in ['drop_','sp_','tree']:
 print(b[b.panel.str.startswith(k)].groupby('term').agg({'beta':['min','max'],'p':['min','max']}).round(3))

pd.DataFrame(blocks,columns='panel block terms unique p adjusted_gap_without'.split()).to_csv('blocks.csv',index=False)
pd.DataFrame(ind,columns='panel term beta group_difference component'.split()).query("term!='mass'").to_csv('decomposition.csv',index=False)
