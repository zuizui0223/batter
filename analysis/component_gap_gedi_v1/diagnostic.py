"""Post-fit diagnostic of conditional unique contribution under cluster deletion."""
from pathlib import Path
src=Path(__file__).resolve().parent/'run.py'
exec(compile(src.read_text().split("for m in ['capture','acoustic']:")[0],str(src),'exec'))
rows=[];compare=[]
for g in ['fruit','pooled']:
 h=pairs[pairs.method.eq('capture')];h=h if g=='pooled' else h[h.guild.eq(g)]
 h=merge_env(h);y='absolute_gap'
 for label,envs0 in [('primary',['upper30']),('lower_adjusted',['upper30','lower'])]:
  # Matched projection losses across two parameterizations; not nested in each other.
  for kind in ['abs','signed']:
   terms=[]
   for e in envs0:
    for c in F:
     term=c+'_'+kind+'@'+e;h[term]=h[c+'_'+kind]*h[e];terms.append(term)
   q=prune(h,terms,y);D0=design(q,terms,y)
   if D0 is None:continue
   _,sse,ss=solve(D0,True)
   compare.append(dict(guild=g,sample=label,kind=kind,partial_within_R2=1-sse/ss,rows=len(q),forests=q.forest.nunique(),species=len(set(q.a)|set(q.b)),pairs=q.pair.nunique()))
   if label!='primary' or kind!='abs':continue
   def unique(q):
    v=design(q,terms,y)
    if v is None:return None
    X,Y=v;_,sse,ss=solve(v,True);p=[]
    for i in range(3):
     xx=np.delete(X,i,axis=1);b=np.linalg.lstsq(xx,Y,rcond=None)[0];drop=float(np.sum((Y-xx@b)**2));p.append((drop-sse)/drop if drop>0 else np.nan)
    return p
   for axis,keys in [('forest',q.forest.unique()),('species',sorted(set(q.a)|set(q.b))),('pair',q.pair.unique())]:
    for key in keys:
     z=q[(q.a!=key)&(q.b!=key)] if axis=='species' else q[q[axis]!=key]
     v=unique(prune(z,terms,y))
     if v is not None:rows.append(dict(guild=g,delete=axis,id=key,**dict(zip(F[:3],v)),top=F[int(np.nanargmax(v))]))
Q=pd.DataFrame(rows);Q.to_csv(O/'partial_R2_deletions.csv',index=False)
summary=Q.groupby(['guild','delete']).agg(deletions=('id','size'),finger_top=('top',lambda s:(s=='finger').sum()),peak_top=('top',lambda s:(s=='peak').sum()),band_top=('top',lambda s:(s=='band').sum()),finger_min=('finger','min'),finger_max=('finger','max')).reset_index()
summary.to_csv(O/'partial_R2_stability.csv',index=False);pd.DataFrame(compare).to_csv(O/'parameterization_R2.csv',index=False)
print(summary.to_string(index=False));print(pd.DataFrame(compare).to_string(index=False))
