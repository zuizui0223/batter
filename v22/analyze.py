from pathlib import Path
import numpy as np,pandas as pd,base64,io,zipfile
from itertools import combinations
o=Path(__file__).resolve().parent
z=o.parent/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))).open('pair_decisions_v09.csv'))
b=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and diet_complete==1").copy()
cols=list(b.filter(regex='^det_'))
t=b[['taxon_key']+cols].drop_duplicates().sort_values('taxon_key').set_index('taxon_key')
assert len(t)==t.index.nunique()==56 and len(b)==222 and len(cols)==10 and (t.sum(axis=1)==100).all()
b['id']=t.index.get_indexer(b.taxon_key)
T=t.to_numpy().astype(int)
assert np.array_equal(T,t.to_numpy())
overlap=np.minimum(np.minimum(T[:,None,None],T[None,:,None]),T[None,None,:]).sum(axis=-1)
def build(focal,context):
    data=[]
    for panel,g in b.groupby('panel_id'):
        for u,v in combinations(g[g.count_total>=focal].sort_values('id').itertuples(),2):
            rest=set(g[g.count_total>=context].id)-{u.id,v.id}
            if not rest:continue
            def gap(r):return abs(u.upper_count/(u.upper_count+r*u.lower_count)-v.upper_count/(v.upper_count+r*v.lower_count))*100
            assert u.effort_ratio==v.effort_ratio
            data.append([panel,u.landscape_id,u.id,v.id,u.id*56+v.id,len(rest),1/u.count_total+1/v.count_total,gap(u.effort_ratio),gap(1),u.effort_ratio,rest])
    d=pd.DataFrame(data,columns='panel forest i j pair rich inv gap raw effort rest'.split())
    return d[d.groupby('pair').forest.transform('nunique')>=2].reset_index(drop=True)
def run(focal,context,cut,perm):
    d=build(focal,context)
    i,j=d.i.values,d.j.values
    L,R=np.array([(u,v) for _,g in d.groupby('pair') for u,v in combinations(g.index,2) if d.forest[u]!=d.forest[v]]).T
    forest=pd.factorize(d.forest)[0]
    pair=d.pair.values[L]
    link=pd.factorize((pair*100+np.minimum(forest[L],forest[R]))*100+np.maximum(forest[L],forest[R]))[0]
    row=np.repeat(np.arange(len(d)),d.rich)
    third=np.concatenate([sorted(s) for s in d.rest])
    def counts(order):
        return np.bincount(row,weights=overlap[order[i[row]],order[j[row]],order[third]]>=cut,minlength=len(d))
    def compare(n,match=False):
        s=(n>0).astype(int)
        sign=s[L]-s[R]
        keep=sign!=0
        if match:
            for col in [d.rich.values,d.effort.values]:
                keep &= np.abs(np.log(col[L]/col[R]))<=np.log(2)+1e-10
        x=np.where(sign[keep]>0,L[keep],R[keep]);y=np.where(sign[keep]>0,R[keep],L[keep])
        h=link[keep];key=pair[keep]
        if not len(h):return None
        w=1/np.bincount(h)[h]
        w/=np.bincount(key,weights=w)[key];w/=w.sum()
        diff=lambda k:d[k].values[x]-d[k].values[y]
        C=np.column_stack([np.ones(len(x)),np.log(d.rich.values[x]/d.rich.values[y]),diff('inv')])
        adj=np.linalg.lstsq(C*np.sqrt(w[:,None]),diff('gap')*np.sqrt(w),rcond=None)[0][0] if np.linalg.matrix_rank(C)==3 else np.nan
        return x,y,w,h,w@diff('gap'),adj
    n=counts(np.arange(56))
    x,y,w,h,beta,adj=compare(n)
    q=pd.DataFrame(dict(a=t.index[i[x]],b=t.index[j[x]],yes=d.panel.values[x],no=d.panel.values[y],fy=d.forest.values[x],fn=d.forest.values[y],link=h,g1=d.gap.values[x],g0=d.gap.values[y],delta=d.gap.values[x]-d.gap.values[y],weight=w))
    def paired(df):return df.groupby(['a','b','link']).delta.mean().groupby(level=[0,1]).mean()
    v=paired(q)
    assert np.isclose(v.mean(),beta)
    match=compare(n,True)
    # Density among all recorded other species, only eligible focal pairs.
    g=d[np.minimum(T[i],T[j]).sum(axis=1)>=cut].copy()
    g['fraction']=n[g.index]/g.rich
    g['pair']=g.pair.astype(str)
    W=1/g.groupby('pair').forest.transform('nunique')/g.groupby(['pair','forest']).panel.transform('size')
    M=pd.get_dummies(g[['pair','panel','inv']],dtype=float).to_numpy()*np.sqrt(W.values[:,None])
    resid=g.fraction.values*np.sqrt(W)
    resid-=M@np.linalg.lstsq(M,resid,rcond=None)[0]
    slope=.1*(resid@(g.gap*np.sqrt(W)))/(resid@resid) if resid@resid>1e-10 else np.nan
    if perm:
        q.to_csv(o/'comparisons.csv',index=False)
        v.to_csv(o/'dyads.csv')
        drops=[]
        for f in sorted(set(q.fy)|set(q.fn)):
            sub=paired(q[(q.fy!=f)&(q.fn!=f)])
            drops.append([f,len(sub),sub.mean()])
        pd.DataFrame(drops,columns=['omit','pairs','beta']).to_csv(o/'delete.csv',index=False)
        rng=np.random.default_rng(20261216)
        draws=[]
        for _ in range(4999):
            r=compare(counts(rng.permutation(56)))
            if r is not None:draws.append(r[-2:])
        null=[]
        for label,obs,vals in zip(['gap','adjusted'],[beta,adj],np.array(draws).T):
            vals=vals[np.isfinite(vals)]
            null.append([label,obs,len(vals),vals.mean(),*np.quantile(vals,[.025,.975]),(1+sum(vals>=obs))/(1+len(vals))])
        pd.DataFrame(null,columns=['metric','obs','draws','mean','lo','hi','upper_tail']).to_csv(o/'null.csv',index=False)
    return [focal,context,cut,g.pair.nunique(),len(v),len(set(q.a)|set(q.b)),len(set(q.fy)|set(q.fn)),len(q),sum(v>0),w@q.g1,w@q.g0,beta,adj,w@(d.raw.values[x]-d.raw.values[y]),w@(d.rich.values[x]-d.rich.values[y]),len(set(d.pair.values[match[0]])) if match else 0,match[-2] if match else np.nan,slope]
rows=[run(a,b,c,k==0) for k,(a,b,c) in enumerate([(5,5,70),(5,5,50),(5,5,90),(10,5,70),(10,10,70)])]
out=pd.DataFrame(rows,columns='focal context overlap eligible pairs taxa forests contrasts positive yes no beta adjusted raw richness_delta matched_pairs matched_beta share_10pp'.split())
out.to_csv(o/'summary.csv',index=False)
print(out.round(3).to_string(index=False))
