"""Does unrelated-by-genus local information predict a pair's departure from its other-forest mean?"""
import numpy as np
import pandas as pd
from analysis import out,load,weights,keys

def build(d):
    g=d.groupby(keys+['forest']).actual.mean().reset_index()
    g['prior']=(g.groupby(keys).actual.transform('sum')-g.actual)/(g.groupby(keys).forest.transform('size')-1)
    a=d.merge(g.drop(columns='actual'),on=keys+['forest'],validate='m:1')
    a['departure']=a.actual-a.prior
    rows=[]
    for _,t in a.groupby('panel'):
        for x in t.itertuples():
            h=t[~t.gh.isin([x.gh,x.gl])&~t.gl.isin([x.gh,x.gl])]
            if not len(h):continue
            assert not {x.gh,x.gl}&(set(h.gh)|set(h.gl))
            rows.append([x.forest,x.panel,x.taxon_hi,x.taxon_lo,x.actual,x.prior,x.departure,
                         len(h),len(set(h.taxon_hi)|set(h.taxon_lo)),h.departure.mean()])
    return pd.DataFrame(rows,columns='forest panel taxon_hi taxon_lo actual prior departure n_ref ref_species shift'.split())

def calculate(h,w,scale):
    y=h.actual.to_numpy()
    baseline=h.prior.to_numpy()
    err=y-baseline
    pred=np.clip(baseline+scale*h['shift'].values,0,100)
    loss=(pred-y)**2
    change=err**2-loss
    r=h.assign(change=change,base=err**2)
    s=r.groupby(['forest','panel'])[['change','base']].mean().groupby(level=0).mean()
    delete=(s.change.sum()-s.change)/(s.base.sum()-s.base)
    return [h.forest.nunique(),len(h[keys].drop_duplicates()),len(h),h.ref_species.min(),
            np.sqrt(w@(err**2)),np.sqrt(w@loss),w@change/(w@(err**2)),w@abs(err),w@abs(pred-y),
            (s.change>0).sum(),delete.min(),delete.max()]
def main():
    rows=[]
    samples=[]
    for k,a in load().query('repeat').groupby('cutoff'):
        x=build(a)
        samples.append(x.assign(k=k))
        for n in [3,1,6]:
            h=x[x.n_ref>=n].copy()
            if h.empty:continue
            for scale in [1,.5]:
                for mode in ['forest','dyad']:
                    rows.append([k,n,scale,mode,*calculate(h,weights(h,mode),scale)])
    tab=pd.DataFrame(rows,columns=('k min_ref scale weighting forests pairs records min_ref_species base_rmse local_rmse '
            'mse_reduction base_mae local_mae improved_forests min_forest_delete max_forest_delete').split())
    tab.to_csv(out/'context.csv',index=False)
    pd.concat(samples).to_csv(out/'local_predictions.csv',index=False)
    print(tab[tab.weighting=='forest'].round(3).to_string(index=False))
if __name__=='__main__':main()
