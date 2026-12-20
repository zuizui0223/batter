"""Post hoc association audit; not confirmatory, no held-out prediction gate."""
from pathlib import Path
import sys,base64,io,sqlite3
import numpy as np,pandas as pd
from scipy.linalg import null_space, block_diag, cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.stats import t
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'v27'))
from common import raw,z,rate
p=Path(__file__).resolve().parent
f=np.load(io.BytesIO(base64.decodebytes((root/'v43/tree.b64').read_bytes())))
names=pd.Index(f['names'])
i,j=np.triu_indices(len(names),1)
a=np.zeros((20,len(names),len(names))); a[:,i,j]=a[:,j,i]=f['v'][f['code']]
C=1-a/a.max((1,2))[:,None,None]
v=np.load(io.BytesIO(z.read('phylogeny_JDF29_verified.npz')))
ix=names.get_indexer(v['names'])
assert min(ix)>=0 and np.array_equal(f['draws'],v['draw_indices'])
np.testing.assert_allclose(C[:,ix][:,:,ix],v['cov_draws'],atol=1e-9)
K=C.mean(0)
db=sqlite3.connect(':memory:'); db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
tra=pd.read_sql("select taxon_key,source_field,numeric_value from trait_source_values where source='functional' and match='exact_archive_key'",db).pivot(index='taxon_key',columns='source_field',values='numeric_value')
cov=pd.read_csv(root/'v42/coverage.csv',index_col=0)
d=raw.query('count_total>=5 and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0').copy()
d['tree']=d.taxon_key.replace({'artibeus_anderseni':'dermanura_anderseni'})
d['ratio']=d.taxon_key.map(cov.v42);d['band']=d.taxon_key.map(tra.Band)
d['ar']=d.taxon_key.map(tra.AR).fillna(d.AR)
d['mass']=d.taxon_key.map(tra.adult_mass_g)
d['obs']=rate(d.upper_count,d.count_total,d.effort_ratio)
d=d[d.tree.isin(names)].copy()
# REML on within-panel orthogonal contrasts, independent species + phylogenetic
# species + random forest slope. Approximate t intervals with forest df.
def reml(X,y,Ds):
    B=null_space(X.T);r=B.T@y
    H=np.array([B.T@D@B for D in Ds]);I=np.eye(len(r))
    def obj(h):
        L=cho_factor(I+np.tensordot(h,H,axes=1))
        inv=cho_solve(L,I);w=inv@r;var=r@w/len(r)
        return 2*np.log(np.diag(L[0])).sum()+len(r)*np.log(var),np.einsum('ij,kij->k',inv-np.outer(w,w)/var,H)
    opt=minimize(obj,np.full(len(Ds),.25),jac=True,bounds=[(0,None)]*len(Ds),method='L-BFGS-B',options={'maxls':60})
    if not opt.success: raise RuntimeError(opt.message)
    L=cho_factor(np.eye(len(y))+sum(h*D for h,D in zip(opt.x,Ds)))
    W=cho_solve(L,X); G=np.linalg.inv(X.T@W)
    beta=G@W.T@y; e=y-X@beta; var=e@cho_solve(L,e)/len(r)
    return beta,np.sqrt(np.diag(G)*var),opt.x*var,var
def one(b,trait,subset,mat=K,draw='mean',slope=True):
    b=b[b[trait].gt(0)].copy()
    g=b.groupby('panel_id').obs
    b=b[(g.transform('size')>=3)&(g.transform('nunique')>1)].sort_values(['panel_id','tree']).copy()
    if b.landscape_id.nunique()<3:return None
    assert not b.duplicated(['panel_id','tree']).any()
    b['y']=(b.groupby('panel_id').obs.rank()-1)/(b.groupby('panel_id').obs.transform('size')-1)-.5
    val=np.log(b.drop_duplicates('tree')[trait]);b['x']=(np.log(b[trait])-val.mean())/val.std()
    Q=block_diag(*[null_space(np.ones((1,len(h)))).T for _,h in b.groupby('panel_id',sort=False)])
    Z=Q@np.eye(len(names))[names.get_indexer(b.tree)]
    F=Q@(pd.get_dummies(b.landscape_id,dtype=float).values*b.x.values[:,None])
    Ds=[Z@mat@Z.T,Z@Z.T]+([F@F.T] if slope else [])
    be,se,vs,e=reml(Q@b[['x']].values,Q@b.y.values,Ds)
    n=b.landscape_id.nunique();crit=t.ppf(.975,n-1)
    return dict(trait=trait,subset=subset,tree=draw,forest_slope=slope,n_rows=len(b),n_forest=n,n_species=b.tree.nunique(),n_panel=b.panel_id.nunique(),beta=be[0],lo=be[0]-crit*se[0],hi=be[0]+crit*se[0],p=2*t.sf(abs(be[0]/se[0]),n-1),phylo_var=vs[0],species_var=vs[1],forest_slope_var=vs[2] if slope else np.nan,residual=e)
def main():
    rows=[]
    for trait in ['band','ar','ratio','mass']:
        for subset,b in [('all',d),('capture',d[d.method=='capture']),('acoustic',d[d.method=='acoustic']),('n10',d[d.count_total>=10])]:
            r=one(b,trait,subset)
            if r:rows.append(r)
        for j,mat in enumerate(C):
            r=one(d,trait,'all',mat,str(j))
            if r:rows.append(r)
        r=one(d,trait,'all',slope=False)
        if r:rows.append(r)
    out=pd.DataFrame(rows)
    out.to_csv(p/'rank_associations.csv',index=False)
    print(out[out.tree.eq('mean')].round(4).to_string(index=False))
    print(out[~out.tree.eq('mean')].groupby('trait').beta.agg(['min','max']))

if __name__=="__main__":
    main()
