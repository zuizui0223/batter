from food_h7 import *
from h7_score import scorer
def scores():
 e=pd.read_csv('h7_pairs.csv')
 out=[];allpairs=[];pred=[]
 for m in [-7,-2,-1]+list(range(len(configs_food))):
  path=('tmp_h7_'+str(-m if m!=-1 else 0)) if m<0 else 'local_'+str(m)
  if not Path(path+'.npz').exists():continue
  with np.load(path+'.npz') as z:
   v=e.copy();v['estimate']=np.nan
   for k,fold in enumerate(folds):
    b=data[data.f.isin(fold)]
    x=z[str(k)+'p']
    if k<10:
     c=b[['f','p','key','q','H']].copy();c['pred']=x
     for j in range(7):c['share'+str(j)]=z[str(k)+'Q'][:,j]
     pred.append(c.assign(model=m))
     continue
    use=(e.f1==fold[0])&(e.f2==fold[1])
    t=e.loc[use]
    index=pd.MultiIndex.from_frame(b[['f','p','key']])
    def pred_for(j,role):
     ix=index.get_indexer(pd.MultiIndex.from_frame(t[['f'+j,'p'+j,role]]))
     assert min(ix)>=0
     return x[ix]
    d1=pred_for('1','a')-pred_for('1','b');d2=pred_for('2','a')-pred_for('2','b')
    v.loc[use,'estimate']=abs(d2)-abs(d1)
    v.loc[use,'conserved']=(d1*d2>0).astype(float)
    v.loc[use,'both_stable']=((d1*t.q1>0)&(d2*t.q2>0)).astype(float)
   assert v.estimate.notna().all()
   if m==-1:assert np.allclose(e.estimate,v.estimate)
   v['error']=abs(v.estimate-v.delta)
   v['magnitude']=abs(v.estimate)
   v['direction']=np.where(abs(v.delta)<1e-10,np.nan,np.where(abs(v.estimate)<1e-10,.5,(v.estimate*v.delta>0)*1.))
   v['joint_hit']=v.direction*v.both_stable
   v=v[v.stable==1].copy()
   allpairs.append(v[['f1','p1','f2','p2','a','b','delta','estimate','error','direction']].assign(model=m))
   common=(v.a=='artibeus_lituratus')&(v.b=='carollia_perspicillata')
   both=v.a.isin(diet.index)&v.b.isin(diet.index)
   paired=lambda q:v.f1.isin(q)&v.f2.isin(q)
   mapped=paired(H.f)
   cases={'all':np.ones(len(v),bool),'diet':both,'H':mapped,'omit':~common}
   for k in [5,10,25]:
    forest=ctx.dropna(subset=['local'+str(k)+'_2']).f
    mask=both&paired(forest)
    cases.update({str(k)+'H':mask&mapped,str(k)+'known':mask,str(k)+'H_other':mask&mapped&~common,str(k)+'other':mask&~common,str(k)+'focal':mask&common})
   for tag,mask in cases.items():
    w=v[mask];g=aggregate(w)
    if not len(w):continue
    dv=w.groupby(['a','b'])[['direction','error','change']].mean()
    out.append([m,tag,len(set(w.f1)|set(w.f2)),len(g),len(w),len(dv),g.direction.mean(),g.change.mean(),g.magnitude.mean(),g.error.mean(),g.both_stable.mean(),g.joint_hit.mean(),dv.direction.mean(),dv.error.mean(),(g.error<g.change).sum()])
 pd.DataFrame(out,columns='model scope forests edges rows dyads direction change magnitude mae both_correct joint_hit equal_dyad_direction equal_dyad_mae wins'.split()).to_csv('food_tests.csv',index=False)
 p=pd.concat(allpairs)
 p.pivot(index=['f1','p1','f2','p2','a','b','delta'],columns='model',values='estimate').to_csv('food_predictions.csv')
 pp=pd.concat(pred)
 for m,name in [(2,'projected'),(5,'known_cube')]:
  t=pp[pp.model==m].copy()
  if not len(t):continue
  for i in range(7):t['score'+str(i)]=t['share'+str(i)]*t.H
  assert np.allclose(t.filter(regex='^score').sum(1,min_count=7),t.H,equal_nan=True)
  t.to_csv('food_'+name+'.csv',index=False)
if __name__=='__main__':scores()
