"""Post-hoc one-index and generalization diagnostics."""
from fit import *
from itertools import product
rng=np.random.default_rng(20261216)
res=[];local=[];deletes=[]
for case in ['main','vouchers2','noMadre','n10']:
    I,J,S,H,Y,E=map(np.array,zip(*build(case)[0]))
    r=M[:,0]-M[:,1];direction=np.sign(r[I]-r[J])
    fit_sign=np.zeros(len(I))
    for l in np.flatnonzero(E):
        g=genera[[I[l],J[l]]]
        keep=(S!=S[l])&~np.isin(genera[I],g)&~np.isin(genera[J],g)
        _,code,n=np.unique(S[keep],return_inverse=True,return_counts=True)
        fit_sign[l]=np.sign(((r[I[keep]]-r[J[keep]])*(2*Y[keep]-1)/n[code]).sum())
    v=pd.DataFrame(dict(a=names[I],b=names[J],forest=S,hit=(1+direction*(2*Y-1))/2,train_sign=fit_sign,learned=(1+fit_sign*direction*(2*Y-1))/2,
        abs_logratio=np.abs(r[I]-r[J]),diet_overlap=np.minimum(F[I],F[J]).sum(axis=1)))[E]
    def report(d,label):
        dy=d.groupby(['a','b']).hit.mean()
        res.append([case,label,d.forest.nunique(),len(dy),len(d),d.groupby('forest').hit.mean().mean(),dy.mean(),d.hit.mean(),d.groupby('forest').learned.mean().mean(),sum(d.train_sign<=0)])
    report(v,'all')
    if case!='main':continue
    report(v[v.diet_overlap>=.7-1e-10],'diet70')
    report(v[v.diet_overlap>=1-1e-10],'diet100')
    q=pd.read_csv(out/'predictions.csv').query('case=="main" and task=="direction"')
    v=v.merge(q,on=['a','b','forest'],validate='1:1')
    v['digit_hit']=(1+np.sign(v.D-.5)*(2*v.observed-1))/2
    v['log_gain']=np.log(2*np.where(v.observed==1,v.D,1-v.D))
    for f,d in v.groupby('forest'):
        local.append([f,len(d),d.digit_hit.mean(),d.log_gain.mean(),d.hit.mean(),d.learned.mean()])
    for col in ['taxon','forest']:
        for val in sorted(set(v.a)|set(v.b) if col=='taxon' else v.forest.unique()):
            sub=v[(v.a!=val)&(v.b!=val)] if col=='taxon' else v[v.forest!=val]
            m=sub.groupby('forest')[['digit_hit','log_gain','hit']].mean().mean()
            deletes.append([col,val,*m])
    v.to_csv(out/'ratio_rows.csv',index=False)
    # Shuffle log digit ratio, retaining the full observation design and shared taxon identities.
    taxa=np.union1d(I,J);i,j=np.searchsorted(taxa,I[E]),np.searchsorted(taxa,J[E])
    vals=r[taxa]
    def weights(g):
        _,idx,cnt=np.unique(g,return_inverse=True,return_counts=True)
        return 1/cnt[idx]/len(cnt)
    W=np.column_stack([weights(S[E]),weights(i*len(taxa)+j)])
    def perm(z):return ((1+np.sign(z[:,i]-z[:,j])*(2*Y[E]-1))/2)@W
    obs=perm(vals[None,:])[0]
    null=perm(vals[np.argsort(rng.random((19999,len(taxa))),axis=1)])
    pd.DataFrame(dict(aggregation=['forest','dyad'],observed=obs,lo=np.quantile(null,.025,axis=0),hi=np.quantile(null,.975,axis=0),two_sided=(1+np.sum(abs(null-.5)>=abs(obs-.5)-1e-12,axis=0))/20000)).to_csv(out/'ratio_shuffle.csv',index=False)
pd.DataFrame(res,columns='set subset forests dyads n equal_forest equal_dyad pooled trained_forest nonpositive_training'.split()).to_csv(out/'ratio.csv',index=False)
pd.DataFrame(local,columns='forest n digit_hit digit_loggain ratio_hit ratio_trained'.split()).to_csv(out/'local.csv',index=False)
pd.DataFrame(deletes,columns='unit removed digit_hit digit_loggain ratio_hit'.split()).to_csv(out/'deletions.csv',index=False)
# Widen to all paired capture panels with verifiable LD3, LD5 on exact names.
c=root/'prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/castillo2020_table1_means.csv'
t2=pd.read_csv(c).query("flag=='ok'").set_index('species')
assert np.allclose(np.log((t2.LD3/t2.LD5).loc[t.index]),r)
b=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and digit_unflagged==1")
b=b[~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])]
b=b.join((t2.LD3/t2.LD5).rename('ratio'),on='taxon_key',how='inner',validate='m:1')
b['n']=b.taxon_key.map(t2.n)
core=set(pd.read_csv(root/'v23/records_main.csv').landscape_id)
primary=pd.read_csv(out/'ratio_rows.csv')
pairs=set(zip(primary.a,primary.b))
assert len(pairs)==47
outrows=[]
for panel,g in b.groupby('panel_id'):
    assert g.effort_ratio.nunique()==1
    for u,w in combinations(g.sort_values('taxon_key').itertuples(),2):
        delta=u.upper_count*w.count_total-w.upper_count*u.count_total
        if delta==0:continue
        hit=(1+np.sign(delta)*np.sign(u.ratio-w.ratio))/2
        outrows.append([u.landscape_id,panel,u.taxon_key,w.taxon_key,hit,(u.taxon_key,w.taxon_key) in pairs,u.landscape_id in core,min(u.count_total,w.count_total),min(u.n,w.n)])
d=pd.DataFrame(outrows,columns='forest panel a b hit old_pair old_forest min_n vouchers'.split())
stat=[]
for key,g in [('all',d),('new_forests',d[~d.old_forest]),('new_dyads',d[~d.old_pair]),('new_both',d[~d.old_pair&~d.old_forest]),('n10',d[d.min_n>=10]),('vouchers2',d[d.vouchers>=2])]:
    s=g.groupby(['forest','panel']).hit.mean().groupby(level=0).mean()
    dy=g.groupby(['a','b','forest']).hit.mean().groupby(level=[0,1]).mean()
    stat.append([key,len(set(g.a)|set(g.b)),len(s),len(dy),len(g),s.mean(),dy.mean(),sum(s>.5)])
pd.DataFrame(stat,columns='subset taxa forests dyads n equal_forest equal_dyad forests_above_half'.split()).to_csv(out/'expanded.csv',index=False)
d.groupby(['forest','panel']).hit.agg(['size','mean']).to_csv(out/'expanded_sites.csv')
