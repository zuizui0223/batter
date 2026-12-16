"""Post-hoc prediction of absolute, effort-adjusted gaps on held forests and genera."""
import numpy as np
import pandas as pd
from support import d,out

def weights(x):
    n=x.groupby(['forest','panel']).gap.transform('size')
    f=1/n/x.groupby('forest').panel.transform('nunique')/x.forest.nunique()
    keys=['taxon_hi','taxon_lo']
    m=x.groupby(keys+['forest']).gap.transform('size')
    w=1/m/x.groupby(keys).forest.transform('nunique')/len(x[keys].drop_duplicates())
    assert np.allclose([f.sum(),w.sum()],1)
    return f.to_numpy(),w.to_numpy()

def predict(x):
    x=x.reset_index(drop=True).copy()
    x['gh']=x.taxon_hi.str.split('_').str[0]
    x['gl']=x.taxon_lo.str.split('_').str[0]
    x['actual']=100*abs(x.y_hi-x.y_lo)
    y=x.actual.values
    r=np.log(x.gap.values)/np.log(1.05)
    pred=np.full((len(x),4),np.nan)
    for (s,g,h),idx in x.groupby(['forest','gh','gl']).indices.items():
        use=(x.forest!=s)&~x.gh.isin([g,h])&~x.gl.isin([g,h])
        t=x[use]
        assert s not in set(t.forest) and not {g,h}&(set(t.gh)|set(t.gl))
        assert t.forest.nunique()>=5 and len(set(t.taxon_hi)|set(t.taxon_lo))>=8 and len(set(t.gh)|set(t.gl))>=5
        w=weights(t)[0]
        a,b=r[use],y[use]
        mid,mu=w@a,w@b
        beta=(w*(a-mid))@(b-mu)/(w@(a-mid)**2)
        pred[idx,0]=mu
        pred[idx,1]=np.clip(mu+beta*(r[idx]-mid),0,100)
        groups=[np.average(b[z],weights=w[z]) for z in [a<=1,a>1]]
        pred[idx,2]=np.where(r[idx]<=1,groups[0],groups[1])
        pred[idx,3]=beta
    assert np.isfinite(pred).all()
    x[['mean','linear','two_groups','slope']]=pred
    return x

def scores(x):
    for name in ['linear','two_groups']:
        e=x['mean']-x.actual
        a=x[name]-x.actual
        v=x[['forest','panel']].copy()
        v['difference']=e**2-a**2
        v['base']=e**2
        by=v.groupby(['forest','panel'])[['difference','base']].mean().groupby(level=0).mean()
        leave=(by.difference.sum()-by.difference)/(by.base.sum()-by.base)
        for label,w in zip(['forest','dyad'],weights(x)):
            yield [name,label,x.forest.nunique(),len(x[['taxon_hi','taxon_lo']].drop_duplicates()),len(x),
                   sum(x.actual==0),np.sqrt(w@e**2),np.sqrt(w@a**2),1-(w@a**2)/(w@e**2),
                   w@abs(e),w@abs(a),sum(by.difference>0),min(leave),max(leave),x.slope.min(),x.slope.max()]

if __name__=='__main__':
    rows=[]
    records=[]
    for k in [5,10]:
        x=predict(d[d.nmin>=k])
        for tag,subset in [('all',x),('between',x[x.between]),('near',x[x.gap<=1.05]),('far',x[x.gap>1.05])]:
            rows.extend([[k,tag,*r] for r in scores(subset)])
        records.append(x.assign(cutoff=k))
    cols=('cutoff subset rule weight forests dyads records ties mean_rmse fitted_rmse mse_reduction '
          'mean_mae fitted_mae forests_improved min_drop_forest max_drop_forest min_slope max_slope')
    t=pd.DataFrame(rows,columns=cols.split())
    t.to_csv(out/'gap.csv',index=False)
    pd.concat(records).to_csv(out/'gap_predictions.csv',index=False)
    print(t.query("subset=='all'").round(4).to_string(index=False))
