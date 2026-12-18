import numpy as np,pandas as pd,sqlite3,base64,io,zipfile,hashlib,sys
from pathlib import Path
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'results'
out.mkdir(parents=True,exist_ok=True)
src=here.parents[1]/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
blob=base64.b64decode(src.read_bytes()) if src.exists() else (here/'frozen.zip').read_bytes()
assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
z=zipfile.ZipFile(io.BytesIO(blob))
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
q=pd.read_csv(here.parent/'vertical_congeners_v2/results/pf_rows.csv')
x=pd.read_sql('select * from trait_source_values',db)
x['k']=x.source+'_'+x.source_field
t=x.pivot(index='taxon_key',columns='k',values='numeric_value').reindex(sorted(set(q.low)|set(q.high)))
assert len(q)==16 and q.pair.nunique()==7 and q.advantage.gt(0).sum()==11
t=t[['jdf_PF','functional_analysis_mass_g','mass_Mass.g','conenna_body.mass','digits_FL']].copy()
t['mass']=t.functional_analysis_mass_g.fillna(t['conenna_body.mass'])
t['other']=t['mass_Mass.g'].fillna(t['conenna_body.mass'])
assert (t[['jdf_PF','mass','other','digits_FL']]>0).all().all()
t.to_csv(out/'species.csv')
for k in ['mass','other','digits_FL','jdf_PF','functional_analysis_mass_g']:
 q[k]=np.log(q.high.map(t[k])/q.low.map(t[k]))
q['pf']=-q.jdf_PF
q['genus']=q.low.str.split('_').str[0]
q['opp']=q.pf*q.mass<0
q['pf_win']=q.pf*q.gap>0
q['heavy_win']=q.mass*q.gap>0
assert (np.sign(q.pf)==q.pred).all()
q.to_csv(out/'rows.csv',index=False)
def aggregate(h,k):
 f=h.groupby(['genus','pair','forest'])[['gap','pf',k,'delta']].mean()
 b=f.groupby(['genus','pair']).mean().reset_index().rename(columns={k:'size'})
 b['w']=1/b.groupby('genus').pair.transform('size')
 return b
def fit(b,cols):
 w=np.sqrt(b.w.to_numpy())
 X=b[cols].to_numpy()*w[:,None]
 y=b.gap.to_numpy()*w
 co=np.linalg.lstsq(X,y,rcond=None)[0]
 assert np.linalg.matrix_rank(X)==len(cols)
 return co,1-((y-X@co)**2).sum()/(y@y)
def evaluate(h,k,name):
 b=aggregate(h,k)
 single=fit(b,['pf'])[0][0]
 co,r=fit(b,['size','pf'])
 ratio=fit(b,['size'])[1]
 cos=np.average(b.pf*b['size'],weights=b.w)/np.sqrt(np.average(b.pf**2,weights=b.w)*np.average(b['size']**2,weights=b.w))
 results.append([name,len(b),b.genus.nunique(),single*scale,co[1]*scale,co[0]*100*np.log(1.1),ratio,r,r-ratio,cos])
 return b
scale=-100*np.log(.9)
results=[]
b=evaluate(q,'mass','primary')
b.to_csv(out/'pairs.csv',index=False)
evaluate(q,'other','alternative_mass')
evaluate(q,'digits_FL','forearm')
evaluate(q.dropna(subset=['functional_analysis_mass_g']),'functional_analysis_mass_g','one_source')
evaluate(q[q.method=='capture'],'mass','capture')
evaluate(q[q.n>=10],'mass','min10')
evaluate(q[~q.pair.str.contains('concolor')],'mass','no_concolor')
folds=[]
for g in b.genus.unique():
 train=evaluate(q[q.genus!=g],'mass','omit_'+g)
 test=b[b.genus==g]
 for cols in [['size'],['pf'],['size','pf']]:
  co,_=fit(train,cols)
  pred=test[cols].to_numpy()@co
  err=pred-test.gap.to_numpy()
  folds.append([g,'+'.join(cols),len(test),100*np.mean(abs(err)),10000*np.mean(err**2),np.mean(pred*test.gap>0)])
res=pd.DataFrame(results,columns='sample pairs genera raw_pf_pp adjusted_pf_pp adjusted_size_pp R2_size R2_both gain cosine'.split())
cv=pd.DataFrame(folds,columns='held_out model pairs MAE_pp MSE_pp2 direction'.split())
res.to_csv(out/'models.csv',index=False)
cv.to_csv(out/'folds.csv',index=False)
print(res.round(3).to_string(index=False))
print(cv.pivot(index='held_out',columns='model',values='MAE_pp'))
print(cv.groupby('model').mean(numeric_only=True))
print(q.groupby('opp')[['pf_win','heavy_win']].sum())
# Withhold both the focal genus and its forest from model fitting.
audit=[]
for mode in ['genus','genus_forest']:
 for (g,f),h in q.groupby(['genus','forest']):
  train=aggregate(q[(q.genus!=g)&((q.forest!=f)|(mode=='genus'))],'mass')
  for cols in [[],['size'],['pf'],['size','pf']]:
   co=fit(train,cols)[0] if cols else []
   pred=h.rename(columns={'mass':'size'})[cols].to_numpy()@co
   for i,y in zip(h.itertuples(),pred):
    audit.append([mode,'+'.join(cols) or 'zero',g,i.pair,f,i.panel,len(train),y,i.gap,100*abs(y-i.gap),np.sign(y*i.gap)])
a=pd.DataFrame(audit,columns='mode model genus pair forest panel train_pairs prediction gap error_pp match'.split())
a.to_csv(out/'predictions.csv',index=False)
keys=['mode','model','genus','pair','forest']
err=a.groupby(keys).error_pp.mean()
for n in [4,3,2]:err=err.groupby(level=list(range(n))).mean()
s=a.groupby(keys[:2]).match.agg(hits=lambda z:sum(z>0),misses=lambda z:sum(z<0))
s['mae']=err
s.to_csv(out/'panel_scores.csv')
print(s)
