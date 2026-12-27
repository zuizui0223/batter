from pathlib import Path
import itertools,re
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent; R=O.parents[1]; F=['finger','peak','band','mass']
p=pd.read_csv(R/'analysis/congeneric_diet_niche_v1/pairs.csv.gz')
food=pd.read_csv(R/'database/tables/food_links.csv.gz',low_memory=False)
f=food.copy();f['label']=f.food.fillna('').str.replace('_',' ',regex=False).str.strip().str.lower().str.replace(r'\s+',' ',regex=True)
f['kind']=np.select([f.food_kind.str.startswith('plant',na=False),f.food_kind.str.contains('pest insect, DNA',case=False,na=False),f.food_kind.str.contains('arthropod, DNA',case=False,na=False)],['plant','pest','arthropod'],default='other')
# Parenthesized order suffix is metadata in the two arthropod source schemas.
f.loc[f.kind.isin(['pest','arthropod']),'label']=f.loc[f.kind.isin(['pest','arthropod']),'label'].str.replace(r'\s+\([a-z]+\)$','',regex=True)
f['valid_name']=f.label.str.fullmatch(r'[a-z]+ [a-z][a-z-]+')&~f.label.str.endswith((' sp',' spp',' indet',' unidentified',' unknown',' cf',' aff'))
# The Fort Drum DNA table is family-level, not binomial-level; keep separately.
f.loc[f.kind.eq('arthropod'),'valid_name']=f.loc[f.kind.eq('arthropod'),'label'].str.fullmatch(r'[a-z]+idae')
f['positive']=f['count'].isna()|f['count'].gt(0)
audit=f.groupby('kind').agg(rows=('label','size'),explicit_nonpositive=('positive',lambda x:(~x).sum()),valid_labels=('valid_name','sum'),underscore=('food',lambda x:x.str.contains('_',na=False).sum())).reset_index()
audit.to_csv(O/'food_audit.csv',index=False)
f=f[f.valid_name&f.positive&f.kind.ne('other')&f.accepted_key.notna()].copy()
for c in ['study','locality','source']:f[c]=f[c].fillna('').str.lower().str.strip()
# Known pooled regional channels are not site-specific study records.
f=f[~f.study.str.contains('regional_link_channels',regex=False)]
def calc(groups,kind,context):
 ans=[]
 for ctx,g in groups:
  lists=g.groupby('accepted_key').label.agg(set);pool=set().union(*lists) if len(lists) else set();N=len(pool)
  for a,b in itertools.combinations(sorted(lists.index),2):
   x,y=lists[a],lists[b];m,n=sorted([len(x),len(y)])
   if m<3:continue
   s=len(x&y);j=s/(m+n-s);z=np.nan
   if len(lists)>=3 and N>=10 and N>1:
    v=n*m/N*(1-m/N)*(N-n)/(N-1)
    if v>0:z=(s-m*n/N)/np.sqrt(v)
   ans.append([kind,context,str(ctx),a+'|'+b,j,z,np.log(m),np.log(n),s,m,n,N,len(lists)])
 return ans
rows=[]
g=f[f.kind=='plant']
rows+=calc(g[(g.study!='')&(g.locality!='')].groupby(['study','locality']),'plant','study_locality')
rows+=calc(g[g.study!=''].groupby('study'),'plant','study')
rows+=calc([('pooled',g)],'plant','pooled')
g=f[f.kind=='pest'];rows+=calc(g[g.study!=''].groupby('study'),'pest','study')
g=f[f.kind=='arthropod'];rows+=calc(g[g.locality!=''].groupby(['source','locality']),'arthropod','locality')
c=pd.DataFrame(rows,columns=['kind','context','label','pair','overlap','excess','log_min','log_max','shared','n1','n2','pool','bat_species'])
# Limit derived context tables to actually observed vertical pairs.
c=c[c.pair.isin(p.pair)].copy()
c.to_csv(O/'diet_contexts.csv',index=False)
a=c.groupby(['kind','context','pair']).agg(overlap=('overlap','mean'),excess=('excess','mean'),log_min=('log_min','mean'),log_max=('log_max','mean'),contexts=('label','nunique'),shared_any=('shared','max')).reset_index()
p['gap']=p.center.abs()
p[F]=p[F].abs();p['samegen']=p.congeneric.astype(float);p['acoustic_distance']=np.sqrt(p.peak**2+p.band**2)
cov=[];eff=[]
def fit(q,cols,y,weight,center=True):
 if center:
  q=q[q.groupby('block').pair.transform('size')>=2]
  z=q[cols+[y]]-q.groupby('block')[cols+[y]].transform('mean')
 else:z=q[cols+[y]]
 if not len(q):return None
 w=1/np.sqrt(q.groupby(weight).pair.transform('size').to_numpy());x=z[cols].to_numpy()*w[:,None];v=z[y].to_numpy()*w
 if np.linalg.matrix_rank(x,tol=1e-9)<len(cols):return None
 return np.linalg.lstsq(x,v,rcond=None)[0]
def analyze(q,lab,spec,model,cols,y,weight='forest',sub='all',center=True):
 q=q.dropna(subset=cols+[y]).copy()
 if center:q=q[q.groupby('block').pair.transform('size')>=2]
 if 'samegen' in cols and q.samegen.nunique()<2:cols=[x for x in cols if x!='samegen']
 nf=q.forest.nunique();sp=sorted(set(q.a)|set(q.b));ns=len(sp);npair=q.pair.nunique()
 b=fit(q,cols,y,weight,center)
 ok=nf>=3 and ns>=10 and npair>=10 and b is not None
 cov.append([lab,spec,model,weight,sub,len(q),nf,ns,npair,q.block.nunique(),ok])
 if not ok:return
 js=[]
 for axis,ids in [('forest',q.forest.unique()),('species',sp)]:
  vv=[]
  for x in ids:
   h=q[q.forest!=x] if axis=='forest' else q[(q.a!=x)&(q.b!=x)]
   v=fit(h,cols,y,weight,center)
   if v is not None:vv.append(v)
  if len(vv)!=len(ids):js.append(np.full(len(cols),np.nan));continue
  z=np.array(vv);js.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)))
 se=np.maximum(*js);df=min(nf,ns)-1;ci=t.ppf(.975,df)*se
 for i,term in enumerate(cols):
  pv=2*t.sf(abs(b[i]/se[i]),df) if np.isfinite(se[i]) and se[i]>0 else np.nan
  eff.append([lab,spec,model,weight,sub,term,nf,ns,npair,len(q),b[i],b[i]-ci[i],b[i]+ci[i],pv])
# Same-family/guild pairs. Fruit only (not omnivores). Acoustic insect guilds only.
for (kind,context),g in a.groupby(['kind','context']):
 lab=kind+'_'+context
 q=p[(p.method=='capture')&p.guild.eq('fruit')] if kind=='plant' else p[(p.method=='acoustic')&p.guild.isin(['aerial','animal_glean','flutter','trawl'])]
 q=q.merge(g,on='pair',validate='many_to_one')
 for spec,traits in [('joint',F),('marginal',['finger','mass'] if kind=='plant' else ['peak','band','mass'])]:
  for sub,h in [('all',q),('congeneric',q[q.congeneric])]:
   for outcome in ['overlap','excess'] if kind=='plant' else ['overlap']:
    cols=traits+[outcome,'log_min','log_max','samegen'];h=h.dropna(subset=cols).copy();h=h[h.groupby('block').pair.transform('size')>=2]
    if not len(h):
     analyze(h,lab,spec,outcome,cols,'gap',sub=sub);continue
    trait='finger' if kind=='plant' else 'acoustic_distance'
    w=1/h.groupby('forest').pair.transform('size')
    h['interaction']=(h[outcome]-np.average(h[outcome],weights=w))*(h[trait]-np.average(h[trait],weights=w))
    for wt in ['forest','pair']:
     analyze(h,lab,spec,outcome,cols,'gap',wt,sub)
     analyze(h,lab,spec,outcome+'_interaction',cols+(['acoustic_distance'] if kind!='plant' else [])+['interaction'],'gap',wt,sub)
# Coarse replication of prior PR129 shared-food result after name/count cleaning.
q=p[(p.method=='capture')&p.family.eq('Phyllostomidae')&p.guild.isin(['fruit','omnivore'])].merge(a[(a.kind=='plant')&(a.context=='pooled')][['pair','shared_any']],on='pair')
q['new_same_food']=q.shared_any.gt(0)
q.groupby(['same_food','new_same_food']).agg(rows=('pair','size'),pairs=('pair','nunique')).reset_index().to_csv(O/'shared_food_change.csv',index=False)
# Reorient lexical signed differences for original signed response, not abs gap.
signed=pd.read_csv(R/'analysis/congeneric_diet_niche_v1/pairs.csv.gz')
for lab,h in [('corrected_shared',q[q.new_same_food]),('old_shared',q[q.same_food])]:
 z=signed.merge(h[['block','pair']].drop_duplicates(),on=['block','pair'])
 analyze(z,lab,'joint','signed',F,'center',center=False)
v=pd.DataFrame(eff,columns=['sample','spec','model','weight','subset','term','forests','species','pairs','rows','beta','lo','hi','p_approx'])
v['holm_primary']=np.nan
idx=v.index[(v['sample']=='plant_study_locality')&(v.spec=='joint')&(v.weight=='forest')&(v.subset=='all')&(((v.model=='overlap')&(v.term=='overlap'))|((v.model=='overlap_interaction')&(v.term=='interaction')))&v.p_approx.notna()]
i=v.loc[idx].sort_values('p_approx').index
if len(i):v.loc[i,'holm_primary']=np.minimum(1,np.maximum.accumulate(v.loc[i,'p_approx'].to_numpy()*np.arange(2,2-len(i),-1)))
cv=pd.DataFrame(cov,columns=['sample','spec','model','weight','subset','rows','forests','species','pairs','panels','fit_gate'])
cv.to_csv(O/'coverage.csv',index=False);v.to_csv(O/'effects.csv',index=False)
print(a.groupby(['kind','context']).pair.nunique())
print(cv[(cv.weight=='forest')&(cv.subset=='all')&cv.model.isin(['overlap','signed'])].to_string(index=False))
print(v[(v.weight=='forest')&(v.subset=='all')&v.term.isin(['overlap','interaction','finger'])&v.model.isin(['overlap','overlap_interaction','signed'])].to_string(index=False))
