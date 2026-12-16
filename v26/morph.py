"""Compare bone proportions and reported wing measurements on exact taxon keys."""
import numpy as np
import pandas as pd
from phylo import data, c, q, age, ix, root, out

names = sorted(set(data.a) | set(data.b))
con = pd.read_csv(root/'prospective/voice_vegetation_validation/inputs/conenna_reported_traits.csv',
                  index_col='species')
lsa = pd.read_csv(q.parent/'traits.csv', index_col='species')
bob = pd.read_csv(q.parents[1]/'sister_vertical_contact/measured_traits.csv',index_col='species')
assert all(t.index.is_unique for t in (con,lsa,bob))
T = c.loc[names, ['FL','LD3','LD4','LD5','n']].copy()
T['R'] = T.LD3/T.LD5
T['D3_FL'] = T.LD3/T.FL
T['FL_D5'] = T.FL/T.LD5
T['D3_D4'] = T.LD3/T.LD4
T['D4_D5'] = T.LD4/T.LD5
T['AR'] = con['aspect.ratio']
T['PF'] = con['peak.f']
T['LSA_AR'] = lsa.AR
T['LSA_WL'] = lsa.WL_N_m2
T['Bob_AR'] = bob.aspect_ratio
T['Bob_RWL'] = bob.relative_loading
T['mass'] = lsa.analysis_mass_g
assert (T.stack()>0).all() and np.allclose(T.D3_D4*T.D4_D5,T.R)
assert np.allclose(T.D3_FL*T.FL_D5,T.R)
G = T.index.str.split('_').str[0].to_numpy()
I,J = (T.index.get_indexer(data[k]) for k in ['a','b'])
X = np.log(T)
diff = X.iloc[I].values-X.iloc[J].values
ratiosign = np.sign(diff[:,X.columns.get_loc('R')])
Y = (2*data.hit.to_numpy()-1)*ratiosign
assert set(Y)=={-1,1}
small = np.abs(np.log(T.FL.values[I]/T.FL.values[J])) <= np.log(1.10)+1e-12

def weights(d):
    # Average panels within each forest, or each repeated dyad within each forest.
    f = (1/d.groupby(['forest','panel']).a.transform('size') /
         d.groupby('forest').panel.transform('nunique') / d.forest.nunique())
    g = (1/d.groupby(['a','b','forest']).a.transform('size') /
         d.groupby(['a','b']).forest.transform('nunique') / len(d[['a','b']].drop_duplicates()))
    assert np.allclose([f.sum(),g.sum()],1)
    return f.to_numpy(),g.to_numpy()

def counts(d):
    return [len(set(d.a)|set(d.b)),d.forest.nunique(),len(d[['a','b']].drop_duplicates()),len(d)]

def partial(z,V=None):
    """First two columns conditional on intercept and all remaining columns."""
    n=len(z)
    Z=np.column_stack([z[:,:2],np.ones(n),z[:,2:]])
    if V is not None:
        Z=np.linalg.solve(np.linalg.cholesky(V),Z)
    y,H=Z[:,:2],Z[:,2:]
    e=y-H@np.linalg.lstsq(H,y,rcond=None)[0]
    return (e[:,0]@e[:,1])/(np.linalg.norm(e[:,0])*np.linalg.norm(e[:,1]))

def compare():
    stats=[]
    for var in ['AR','LSA_AR','Bob_AR','LSA_WL','Bob_RWL','PF']:
        for conf in ['FL','mass']:
            t=T[['R',var,conf]].dropna()
            rr=t.rank().values
            drop=[]
            for gn in sorted(set(t.index.str.split('_').str[0])):
                sub=t[t.index.str.split('_').str[0]!=gn]
                drop.append(partial(sub.rank().values))
            m=t[t.index.isin(ix)]
            ids=[ix[s] for s in m.index]
            part=[]
            for tree in age:
                A=tree[np.ix_(ids,ids)]
                assert np.allclose(np.diag(A),0)
                part.append(partial(np.log(m.values), A.max()-A))
            stats.append([var,conf,len(t),partial(rr[:,:2]),partial(rr),min(drop),max(drop),
                          len(m),partial(np.log(m.values)),np.median(part),min(part),max(part)])
    s=pd.DataFrame(stats,columns=('trait adjust n rho partial_rank min_drop_genus max_drop_genus '
                   'n_tree partial_log_tree_taxa bm_median bm_min bm_max').split())
    s.to_csv(out/'morphology.csv',index=False)
    print(s.round(3).to_string(index=False))

def direction():
    rows=[]
    for name,mask in [('all',np.ones(len(data),bool)),('FL10pct',small),('n10',data.min_n>=10),
                      ('vouchers2',data.vouchers>=2),('congeneric',data.congeneric),
                      ('different_genera',~data.congeneric),('FL10pct_n10',small & (data.min_n>=10))]:
        d=data[mask]
        f,w=weights(d)
        for v in ['R','D3_FL','FL_D5','D3_D4','D4_D5','FL']:
            z=diff[mask,X.columns.get_loc(v)]
            hit=0.5+0.5*np.sign(z)*Y[mask]
            rows.append([name,v,*counts(d),f@hit,w@hit,(z==0).sum()])
    s=pd.DataFrame(rows,columns='subset trait taxa forests dyads records equal_forest equal_dyad ties'.split())
    s.to_csv(out/'direction.csv',index=False)
    print(s.query("trait=='R' or subset=='all'").round(3).to_string(index=False))

if __name__=='__main__':
    direction()
    compare()
