from pathlib import Path
import pandas as pd,numpy as np,itertools
P=Path(__file__).resolve().parent;I=P/'inputs';O=P/'outputs';R=P.parents[1];rng=np.random.default_rng(20261229)
def read(f):return pd.read_csv(f)
def key(x):
 import re
 if pd.isna(x):return None
 s=str(x).lower().strip()
 return s if re.fullmatch(r'[a-z]+ [a-z]+(?:-[a-z]+)?',s) and s.split()[1] not in ('sp','spp','cf','aff','unknown','indet','unidentified') else None
# New, same support decomposition: I(group; fine) = I(group; order) + I(group; fine|order).
# No taxonomy imputation to missing taxa. Equal group weight and equal sample weight.
def calc(a,cols,labs,orders):
 n=len(labs);arr=np.stack([a[cols==g].mean(0) for g in labs])
 def mi(x):
  bar=x.mean(0);mask=x>0
  num=np.divide(x,bar,out=np.ones_like(x),where=bar>0)
  return np.sum(np.where(mask,x*np.log2(np.maximum(num,1e-300)),0))/n
 return np.array([mi(arr),mi(arr@orders)])
res=[];memb=[]
def run(g,unit,scope,rank,threshold=10):
 z=g[['group','sample','order',rank]].dropna().drop_duplicates()
 # nested taxonomy: fine identity is explicit order + fine taxon
 z['fine']=z.order+'|'+z[rank];z=z[['group','sample','order','fine']].drop_duplicates()
 n_by=z.groupby('group')['sample'].nunique()
 z=z[z.group.isin(n_by[n_by.ge(3)].index)]
 if z.group.nunique()<2:return
 a=z.assign(v=1).pivot_table(index=['group','sample'],columns='fine',values='v',fill_value=0)
 a=a[a.sum(axis=1)>0];X=a.to_numpy(float,copy=True);X/=X.sum(1,keepdims=True)
 cols=a.index.get_level_values('group').to_numpy();labs=sorted(set(cols));o=[k.split('|',1)[0] for k in a.columns];orank=sorted(set(o));M=np.array([[v==u for u in orank] for v in o],float)
 est=calc(X,cols,labs,M); null=np.stack([calc(X,rng.permutation(cols),labs,M) for _ in range(999)])
 inc=est[0]-est[1]; dn=null[:,0]-null[:,1]
 res.append([unit,scope,rank,threshold,len(labs),len(a),len(a.columns),len(orank),*est,inc,inc/est[0] if est[0]>0 else np.nan,*null.mean(0),dn.mean(),(1+sum(dn>=inc))/1000,(1+sum(null[:,1]>=est[1]))/1000])
 memb.extend([[unit,scope,rank,threshold,g,int(sum(cols==g))] for g in labs])
J=read(I/'jinan_incidence.csv.gz')
for t,rank,strict in itertools.product([1,10,25],['family','prey'],[False,True]):
 d=J[J.kind.eq('diet')&J.reads.ge(t)];e=J[J.kind.eq('env')&J.reads.ge(t)]
 if strict:e=e[e[rank].eq(e['alternate_'+rank])&e.order.eq(e.alternate_order)]
 common=set(zip(e.order,e[rank]));d=d[[k in common for k in zip(d.order,d[rank])]]
 for p,g in d.groupby('period'):run(g,'Jinan_period'+str(p),'shared_traps_concordant' if strict else 'shared_traps_displayed',rank,t)
# Previously recovered named molecular samples; new nested decomposition, not new source material.
f=I/'named_sample_links.csv.gz'
if not f.exists():
 G=R/'analysis/prey_functional_niche_v1';a=read(G/'input_pr165_diets.csv.gz');a['group']=a.accepted_key;a['unit']=a.study;a['prey']=a.prey.map(key)
 b=read(G/'input_pr168_montana.csv.gz');b=b[b.primary.eq(True)].copy();b['group']=b.bat;b['unit']='Montana|'+b.cluster;b['prey']=b.prey_species.map(key)
 cols=['unit','group','sample','order','prey'];a=pd.concat([a[cols],b[cols]]).dropna().drop_duplicates();a.to_csv(f,index=False,compression={'method':'gzip','mtime':0})
a=read(f)
for u,g in a.groupby('unit'):
 # named same-source samples, no available prey denominator
 run(g,u,'recorded_diet_only','prey',0)
d=pd.DataFrame(res,columns=['unit','scope','rank','min_reads','groups','samples','fine_taxa','orders','MI_fine_bits','MI_order_bits','MI_within_order_bits','fraction_within_order','null_fine','null_order','null_within_order','p_within_order','p_order'])
d['excess_order_bits']=d.MI_order_bits-d.null_order
d['excess_within_order_bits']=d.MI_within_order_bits-d.null_within_order
d['excess_fraction_within_order']=d.excess_within_order_bits/(d.excess_within_order_bits+d.excess_order_bits)
d.to_csv(O/'nested_diet_partition.csv',index=False)
pd.DataFrame(memb,columns=['unit','scope','rank','min_reads','group','samples']).to_csv(O/'nested_diet_membership.csv',index=False)
