import sys,sqlite3,shutil,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint
P=Path(__file__).resolve().parent
base,out=map(Path,sys.argv[1:3]); assert base.resolve()!=out.resolve()
shutil.copy2(base,out); b=sqlite3.connect(base); c=sqlite3.connect(out)
g=pd.read_sql('select * from int_guild_concept_v5',c)
e=pd.read_csv(P/'evidence.csv').fillna('')
unknown=g.guild_v5.eq('unknown'); assert len(g)==312 and unknown.sum()==68
assert set(e.concept_key)<=set(g.loc[unknown,'concept_key'])
g['guild_v6']=g.guild_v5;g['status_v6']=g.status_v5;g['v6_modes']='';g['v6_evidence_n']=0
for i,r in g[unknown].iterrows():
 d=e[e.concept_key.eq(r.concept_key)]; a=d[d.decision.eq('accept')]
 g.loc[i,'v6_evidence_n']=len(d)
 g.loc[i,'v6_modes']=';'.join(sorted(set(m for s in d.reported_modes for m in s.split(';') if m)))
 if len(a):
  assert a.typical_guild.nunique()==1 and r.prior_status!='conflict'
  g.loc[i,['guild_v6','status_v6']]=[a.typical_guild.iloc[0],'v6_'+a.evidence_type.iloc[0]]
assert g.loc[~unknown,'guild_v6'].equals(g.loc[~unknown,'guild_v5'])
assert g.loc[g.concept_key.eq('myotis_albescens'),'guild_v6'].iloc[0]=='unknown'
m=pd.read_csv(P/'mulanje_s6.csv'); f=pd.read_csv(P/'mulanje_fruit_species.csv')
assert m[['fruit_ground','fruit_canopy','animal_ground','animal_canopy','animal_harp']].sum().tolist()==[72,62,231,9,349]
assert m[['fruit_ground','fruit_canopy','animal_ground','animal_canopy','animal_harp']].sum(axis=1).tolist()==[56,140,85,268,110,31,10,23]
diff=f.iloc[:,1:].sum().to_numpy()-(m.fruit_ground+m.fruit_canopy.fillna(0)).to_numpy()
assert diff.tolist()==[0,2,0,0,0,0,0,0] # Table 2 vs S6 mismatch: quarantine site 2 bounds
assert m.canopy_net_hours.notna().sum()==7
m['source']='Curran et al. 2012 Table 1 & S6; doi:10.1017/S0266467412000193'
m['scope']='one mountain landscape; sites not independent forests; coarse guilds only'
bounds=[]; contrasts=[]
for _,r in m.iterrows():
 if pd.isna(r.canopy_net_hours):continue
 for _,s in f.iterrows():
  n=int(s[str(r.site)]); 
  if not n or r.site==2:continue
  lo=max(0,n-int(r.fruit_ground));hi=min(n,int(r.fruit_canopy))
  bounds.append(dict(site=r.site,source_taxon=s.source_taxon,total=n,upper_min=lo,upper_max=hi,lower_min=n-hi,lower_max=n-lo,source='Table 2 + S6',scope='mathematical bound; not raw joint cells'))
 if (r.fruit_ground+r.fruit_canopy)>0 and (r.animal_ground+r.animal_canopy)>0:
  frac=lambda l,u:(u/r.canopy_net_hours)/(l/r.ground_net_hours+u/r.canopy_net_hours)
  pf=frac(r.fruit_ground,r.fruit_canopy);pa=frac(r.animal_ground,r.animal_canopy)
  contrasts.append(dict(site=int(r.site),fruit_upper_fraction=pf,animal_upper_fraction=pa,difference=pf-pa))
z=pd.DataFrame(bounds); contrast=pd.DataFrame(contrasts)
# Simandou: sharp cell bounds given original row totals, method occurrence, site occurrence and pooled method counts.
s=pd.read_csv(P/'simandou_table63.csv'); assert s.total.sum()==275 # published method total is 276; one-count mismatch
assert s[['ground_present','canopy_present','harp_present']].sum().tolist()==[12,7,12]
assert s[['lowland_present','highland_present']].sum().tolist()==[17,10]
# cells: ground low, ground high, canopy low, harp low, harp high
N=len(s); cells=['ground_low','ground_high','canopy_low','harp_low','harp_high'];mat=[];lower=[];upper=[]
def constraint(idx,l,u):
 v=np.zeros(N*5);v[idx]=1;mat.append(v);lower.append(l);upper.append(u)
for i,r in s.iterrows():
 idx=np.arange(5)+5*i
 constraint(idx,r.total,r.total)
 for js,p in [([0,1],r.ground_present),([2],r.canopy_present),([3,4],r.harp_present),([0,2,3],r.lowland_present),([1,4],r.highland_present)]:
  constraint(idx[js],int(p),np.inf if p else 0)
for js,n in [([0,1],63),([2],73),([3,4],140)]:
 constraint([5*i+j for i in range(N) for j in js],n-1,n)
con=LinearConstraint(np.array(mat),lower,upper); bd=Bounds(np.zeros(N*5),np.repeat(s.total.to_numpy(),5)); opts=dict(time_limit=10)
rows=[]
for i,r in s.iterrows():
 for j,k in enumerate(cells):
  v=np.zeros(N*5);v[5*i+j]=1
  a=milp(v,integrality=np.ones(N*5),bounds=bd,constraints=con,options=opts)
  h=milp(-v,integrality=np.ones(N*5),bounds=bd,constraints=con,options=opts)
  assert a.success and h.success,(i,j,a.message,h.message)
  rows.append(dict(source_taxon=r.source_taxon,cell=k,min_count=round(a.fun),max_count=round(-h.fun),source='Fahr and Ebigbo Table 6.2/6.3',scope='conditional bounds with one unallocated count discrepancy; not observed joint counts'))
sb=pd.DataFrame(rows)
eff=pd.DataFrame([('ground_low',77.0),('ground_high',89.4),('canopy_low',28.4),('harp_low',52.3),('harp_high',59.2)],columns=['cell','hours'])
eff['source']='Simandou chapter 6, Table 6.2 and text; 12m net equivalent for ground'
cov=pd.read_sql("select distinct landscape_id,concept_key from int_layer_obs where tier='A'",c).merge(g,on='concept_key',validate='m:1').groupby('landscape_id').agg(before=('guild_v5',lambda x:int(x.ne('unknown').sum())),after=('guild_v6',lambda x:int(x.ne('unknown').sum()))).reset_index()
audit=pd.read_csv(P/'forest_audit.csv')
for key,frame in [('guild_concept',g),('guild_evidence',e),('mulanje_group_counts',m),('mulanje_fruit_margins',f),('mulanje_fruit_bounds',z),('mulanje_group_contrast',contrast),('simandou_presence',s),('simandou_bounds',sb),('simandou_effort',eff),('forest_intake',audit),('tierA_coverage',cov)]:
 frame.to_sql('int_'+key+'_v6',c,index=False,if_exists='fail'); frame.to_csv(P/(key+'_v6.csv'),index=False)
g[g.guild_v6.eq('unknown')].to_csv(P/'residual_v6.csv',index=False)
c.commit()
tables=[t[0] for t in b.execute("select name from sqlite_master where type='table'")]
for t in tables:
 assert b.execute('select sql from sqlite_master where name=?',(t,)).fetchone()==c.execute('select sql from sqlite_master where name=?',(t,)).fetchone()
 assert b.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall()==c.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall(),t
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
res=dict(base_has_repo_census_v4='int_repo_scan' in tables,prior_tables_unchanged=len(tables),integrity='ok',classified=int(g.guild_v6.ne('unknown').sum()),remaining=int(g.guild_v6.eq('unknown').sum()),new_typical=int((unknown & g.guild_v6.ne('unknown')).sum()),new_evidence_keys=e.concept_key.nunique(),tierA_forests=len(cov),improved_tierA=int(cov.after.gt(cov.before).sum()),new_tierA=0,mulanje_sites=8,mulanje_paired=7,mulanje_capture_total=723,mulanje_group_comparisons=len(contrast),mulanje_group_positive=int(contrast.difference.gt(0).sum()),mulanje_fruit_bounds=len(z),mulanje_site2_fruit_margin_discrepancy=2,simandou_species=len(s),simandou_row_total=275,simandou_printed_total=276,simandou_bounds=len(sb),simandou_exact_positive_cells=int(((sb.min_count==sb.max_count)&(sb.min_count>0)).sum()),total_observation_rows=c.execute('select count(*) from int_layer_obs').fetchone()[0])
(P/'result.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
