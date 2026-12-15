from pathlib import Path
from itertools import combinations
from collections import defaultdict
from scipy.spatial.distance import cdist
import numpy as np,pandas as pd,base64,io,zipfile
o=Path(__file__).resolve().parent
z=o.parent/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))).open('pair_decisions_v09.csv'))
b=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and joint_JDF==1 and digit_unflagged==1").copy()
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t=b[['taxon_key']+cols].drop_duplicates().sort_values('taxon_key').set_index('taxon_key')
assert len(t)==t.index.nunique()==29 and len(b)==142 and t.notna().all().all()
b['id']=t.index.get_indexer(b.taxon_key)
def build(focal,other):
    rows=[]
    for panel,g in b.groupby('panel_id'):
        neighbors=set(g[g.count_total>=other].id)
        for u,v in combinations(g[g.count_total>=focal].sort_values('id').itertuples(),2):
            rest=neighbors-{u.id,v.id}
            if not rest:continue
            assert u.effort_ratio==v.effort_ratio
            def gap(r):return abs(u.upper_count/(u.upper_count+r*u.lower_count)-v.upper_count/(v.upper_count+r*v.lower_count))*100
            rows.append([panel,u.landscape_id,u.id,v.id,u.id*29+v.id,len(rest),1/u.count_total+1/v.count_total,gap(u.effort_ratio),gap(1),rest])
    d=pd.DataFrame(rows,columns='panel forest i j pair rich inv gap raw rest'.split())
    mat=np.array([[i in s for i in range(29)] for s in d.rest])
    edges=[(i,j) for _,g in d.groupby('pair') for i,j in combinations(g.index,2) if d.forest[i]!=d.forest[j]]
    return d,mat,np.array(edges).T
def calc(d,mat,edges,c,k,perm=False):
    X=(t[c]/t[c].std()).values
    D=cdist(X,X)/np.sqrt(len(c))
    i,j=d.i.values,d.j.values
    r=np.arange(len(d))
    def status(D):
        M=np.maximum(D[i],D[j]);M[r,i]=M[r,j]=np.inf
        nearest=M.argsort(axis=1,kind='stable')[:,:k]
        return mat[r[:,None],nearest].any(axis=1)
    s=status(D)
    left,right=edges
    f=pd.factorize(d.forest)[0]
    p=d.pair.values[left]
    link=(p*100+np.minimum(f[left],f[right]))*100+np.maximum(f[left],f[right])
    link=pd.factorize(link)[0]
    def contrasts(s):
        delta=s[left].astype(int)-s[right]
        keep=delta!=0
        h=link[keep];key=p[keep]
        w=1/np.bincount(h)[h]
        w/=np.bincount(key,weights=w)[key]
        return keep,delta[keep],w/w.sum()
    keep,sign,w=contrasts(s)
    x=np.where(sign>0,left[keep],right[keep]);y=np.where(sign>0,right[keep],left[keep])
    def diff(field):return d[field].values[x]-d[field].values[y]
    beta=w@diff('gap')
    def adj(A):
        Q=np.sqrt(w)[:,None]*A
        resid=np.sqrt(w)-Q@np.linalg.lstsq(Q,np.sqrt(w),rcond=None)[0]
        if resid@resid<1e-10:return np.nan
        return (resid@(np.sqrt(w)*diff('gap')))/(resid@resid)
    C=np.column_stack([np.log(d.rich.values[x]/d.rich.values[y]),diff('inv')])
    P=pd.get_dummies(d.panel,dtype=float).values
    q=pd.DataFrame(dict(pair=d.pair.values[x],yes=d.forest.values[x],no=d.forest.values[y],link=link[keep],g1=d.gap.values[x],g0=d.gap.values[y],delta=diff('gap'),weight=w))
    if perm:
        rng=np.random.default_rng(20261216);null=[]
        gap=d.gap.values[left]-d.gap.values[right]
        for _ in range(4999):
            order=rng.permutation(29)
            hit,dirn,wt=contrasts(status(D[order][:,order]))
            null.append(wt@(gap[hit]*dirn))
        pd.DataFrame(dict(beta=null)).to_csv(o/'null_draws.csv',index=False)
        pd.DataFrame([[beta,np.mean(null),*np.quantile(null,[.025,.975]),(1+sum(v>=beta for v in null))/5000]],columns=['observed','mean','lo','hi','upper_tail']).to_csv(o/'null.csv',index=False)
        q['species_a']=t.index[i[x]];q['species_b']=t.index[j[x]]
        q['panel_yes']=d.panel.values[x];q['panel_no']=d.panel.values[y]
        q.to_csv(o/'comparisons.csv',index=False)
        cuts=[]
        for field,keys in [('forest',set(q.yes)|set(q.no)),('taxon',set(q.species_a)|set(q.species_b))]:
            for v in sorted(keys):
                sub=q[(q.yes!=v)&(q.no!=v)] if field=='forest' else q[(q.species_a!=v)&(q.species_b!=v)]
                cuts.append([field,v,sub.pair.nunique(),sub.groupby(['pair','link']).delta.mean().groupby(level=0).mean().mean()])
        pd.DataFrame(cuts,columns=['unit','omit','pairs','beta']).to_csv(o/'deletion.csv',index=False)
        by=q.groupby(['species_a','species_b','link']).delta.mean().groupby(level=[0,1]).mean()
        assert np.isclose(by.mean(),beta)
        by.to_csv(o/'dyads.csv')
    return [q.pair.nunique(),len(set(q.yes)|set(q.no)),len(q),len(set(i[x])|set(j[x])),w@q.g1,w@q.g0,beta,w@diff('raw'),w@diff('rich'),adj(C),adj(np.column_stack([P[x]-P[y],diff('inv')])),(q.groupby(['pair','link']).delta.mean().groupby(level=0).mean()>0).sum()]
rows=[]
for focal,other,k,size in [(5,5,3,5),(5,5,1,5),(5,5,5,5),(10,5,3,5),(10,10,3,5),(5,10,3,5),(5,5,3,4)]:
    rows.append([focal,other,k,size,*calc(*build(focal,other),cols[:size],k,not rows)])
out=pd.DataFrame(rows,columns='focal context k features pairs forests comparisons taxa yes no beta raw richness_delta adjusted panel_adj positive'.split())
out.to_csv(o/'summary.csv',index=False)
print(out.round(3).to_string(index=False))
