"""Compare signs on identical focal sets. Additional diagnostics, not held-out model evaluation."""
from analysis import *
from itertools import permutations,product
def pairs(table):
    items=[]
    for (f,g),t in table.groupby(['forest','guild']):
        if len(t)<2:continue
        for a,b in combinations(t.sort_values('sp').itertuples(),2):
            d=a.d-b.d;dy=a.y-b.y
            sign=lambda t:0 if abs(t)<1e-12 else int(np.sign(t))
            items.append(dict(forest=f,guild=g,n=len(t),s1=a.sp,s2=b.sp,d1=a.d,d2=b.d,q1=a.y,q2=b.y,diff_d=abs(d),diff_q=abs(dy),
             tied=int(not sign(dy)),correct=.5+.5*sign(d)*sign(dy) if sign(dy) else np.nan,genus_equal=int(a.sp.split('_')[0]==b.sp.split('_')[0])))
    return pd.DataFrame(items)
def agg(tag,z):
    r=pairs(z)
    if r.empty:return []
    sub=r[r.tied==0]
    results=[]
    for group,u in [('both',sub),('fruit',sub[sub.guild=='fruit']),('animal',sub[sub.guild=='animal'])]:
        if u.empty:continue
        m=u.groupby(['forest','guild']).correct.mean().groupby(level=0).mean()
        results.append(dict(sample=tag,group=group,forests=len(m),cells=u[['forest','guild']].drop_duplicates().shape[0],species=len(set(u.s1)|set(u.s2)),
         unique_pairs=len(u[['s1','s2']].drop_duplicates()),nonties=len(u),points=u.correct.sum(),raw=u.correct.mean(),balanced=m.mean(),above_half=(m>.5).sum(),
         loo_min=(m.sum()-m.max())/(len(m)-1) if len(m)>1 else np.nan,loo_max=(m.sum()-m.min())/(len(m)-1) if len(m)>1 else np.nan))
    return results
def fixed_order(z,name):
    sp=z.drop_duplicates('sp').set_index('sp').sort_index()
    blocks=list(sp.groupby([sp.guild,sp.index.str.split('_').str[0]]).indices.values())
    n=math.prod(math.factorial(len(b)) for b in blocks)
    orig=sp.d.to_numpy();d=np.tile(orig,(n,1))
    for i,case in enumerate(product(*[list(permutations(b)) for b in blocks])):
        for b,k in zip(blocks,case):d[i,b]=orig[list(k)]
    obs=pairs(z).dropna(subset=['correct'])
    scores=[];rho=[]
    for f,t in obs.groupby('forest'):
        loc=[];loc2=[]
        for g,p in t.groupby('guild'):
            v=d[:,sp.index.get_indexer(p.s1)]-d[:,sp.index.get_indexer(p.s2)]
            loc.append((1+np.sign(v)*np.sign((p.q1-p.q2).values)).mean(1)/2)
        scores.append(np.mean(loc,axis=0))
    val=np.mean(scores,axis=0)
    return dict(sample=name,exact_assignments=n,observed=val[0],expected=val.mean(),p_high=(val>=val[0]-1e-10).mean())
def main():
    z=pd.read_csv(R/'joint_cohort.csv')
    c=pd.read_csv(R/'candidate_species.csv').query('observed==1 and include_cell==1').copy()
    c=c.rename(columns={'y':'regional_q','measured_q':'y'})
    ep=pd.read_csv(R/'external.csv')
    r=pairs(c);save(r,'matched_pairs')
    reg=pd.read_csv(R/'cells.csv').query("scenario=='main'")[['forest','guild','q_obs','q_null','d_obs','d_null','n','pool']]
    reg=reg.merge(r.groupby(['forest','guild']).agg(observed_local_q_gap=('diff_q','mean'),d_check=('diff_d','mean'),order=('correct','mean'),order_n=('correct','count')).reset_index(),on=['forest','guild'],validate='1:1')
    assert len(reg)==14 and np.allclose(reg.d_obs,reg.d_check)
    save(reg.drop(columns=['d_check']),'matched_cells')
    save(pairs(z),'local_pairs')
    sets={'regional_same':c,'regional_min3':c[c.groupby(['forest','guild']).sp.transform('size')>=3],'all_min2':z,
        'all_min3':z[z.groupby(['forest','guild']).sp.transform('size')>=3],
        'Iwokrama':ep[ep.forest=='Iwokrama'],'Pakitza':ep[ep.forest=='Pakitza']}
    detail=[];exact=[]
    for k,t in sets.items():
        detail+=agg(k,t);exact.append(fixed_order(t,k))
    b=pd.DataFrame(detail)
    save(b,'order');save(exact,'exact_order')
    print(b[b.group=='both'].round(5).to_string(index=False));print(pd.DataFrame(exact).round(5).to_string(index=False))
    assert len(r)==107 and len(set(r.s1)|set(r.s2))==15
    assert len(r[['s1','s2']].drop_duplicates())==44
    assert len(r[['forest','guild']].drop_duplicates())==14
    a=pd.read_csv(R/'within_guild.csv').query("scenario=='main' and permuted_within=='genus' and metric=='accuracy' and group=='all'").iloc[0]
    ref=pd.DataFrame(exact).set_index('sample').loc['all_min3']
    assert abs(ref.observed-a.value)<1e-10 and abs(ref.p_high-a.p_high)<1e-10
    splits=[]
    for ge in sorted(set(z.sp.str.split('_').str[0])):
        t=z[z.sp.str.split('_').str[0].ne(ge)].copy()
        t=t[t.groupby(['forest','guild']).sp.transform('size')>=2]
        row=agg(ge,t)[0];row.update(fixed_order(t,ge));splits.append(row)
    save(splits,'order_omit_genus')
    # Audit eligibility for displacement designs from unfiltered d, before the diet selection.
    y,km=inputs();y=y[y.d.notna()&(y.N>=5)]
    cs=[]
    for g,t in y.groupby('genus'):
        for s1,s2 in combinations(sorted(t.sp.unique()),2):
            f1,f2=[set(t.forest[t.sp==s]) for s in (s1,s2)]
            if not f1&f2:continue
            cs.append(dict(s1=s1,s2=s2,both=len(f1&f2),only1=len(f1-f2),only2=len(f2-f1),both_sites='|'.join(sorted(f1&f2)),
             recorded1='|'.join(sorted(f1-f2)),recorded2='|'.join(sorted(f2-f1))))
    assert len(cs)==15 and sum(min(c['only1'],c['only2'],c['both'])>=2 for c in cs)==0
    save(cs,'displacement_eligibility')
if __name__=='__main__':main()
