"""Reproduce the v28 gap estimates and partition out-of-sample loss."""
from pathlib import Path
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
keys=['taxon_hi','taxon_lo']
def load():
    d=pd.read_csv(out.parent/'v28/gap_predictions.csv')
    d['visits']=d.groupby(['cutoff']+keys).forest.transform('nunique')
    d['repeat']=d.visits>=3
    d['dist']=100*(d.gap-1)
    d['zone']=pd.cut(d.dist,[-1,2.5,5,10,20,np.inf],labels=False)
    d['ref']=(d.actual-d['mean'])**2
    d['fit']=(d.actual-d.linear)**2
    d['gain']=d.ref-d.fit
    d['near']=(d.dist<=5).astype(float)
    return d
def weights(t,mode='forest'):
    if mode=='dyad':
        w=1/t.groupby(keys+['forest']).panel.transform('size')/t.groupby(keys).forest.transform('nunique')
    else:
        w=1/t.groupby('panel').forest.transform('size')/t.groupby('forest').panel.transform('nunique')
    return w/w.sum()

def avg(t,x,cols):
    return (x*t.w).groupby([t[k] for k in cols]).transform('sum')/t.groupby(cols).w.transform('sum')

def partition(t,w):
    t=t.assign(w=w/w.sum())
    y=t.actual
    mu=avg(t,y,keys)
    yf=avg(t,y,keys+['forest'])
    between=t.w@(yf-mu)**2
    within=t.w@(y-yf)**2
    assert np.isclose(between+within,t.w@(y-mu)**2)
    vals=[t.forest.nunique(),len(t[keys].drop_duplicates()),len(t),t.w@t.dist,t.w@t.near,
          np.sqrt(t.w@(t.dist-t.w@t.dist)**2),t.w@y,between,within]
    for name in ['mean','linear']:
        err=y-t[name]
        e=avg(t,err,keys)
        total=t.w@err**2
        center=t.w@e**2
        change=t.w@(err-e)**2
        assert np.isclose(total,center+change)
        vals.extend([total,center,change])
    vals.extend([1-(t.w@t.fit)/(t.w@t.ref),t.w@t.gain])
    return vals

def matched(d,cols):
    # Use equal weights for shared distance bands within each shared panel.
    cut=d[d.groupby(cols).repeat.transform('nunique')==2].copy()
    arm=cut.groupby(cols+['repeat']).panel.transform('size')
    strata=cut.groupby('panel').zone.transform('nunique') if 'zone' in cols else 1
    cut['wt']=1/arm/strata/cut.groupby('forest').panel.transform('nunique')
    for _,h in cut.groupby('repeat'):
        assert np.isclose(h.wt.sum(),cut.forest.nunique())
    return cut

def main():
    d=load()
    rows=[]
    sites=[]
    for k,h in d.groupby('cutoff'):
        for tag,v in [('full',h),('panel',matched(h,['panel'])),('panel_R',matched(h,['panel','zone']))]:
            for g,t in [('repeat',v[v.repeat]),('other',v[~v.repeat]),('all',v)]:
                if g=='all' and tag!='full':continue
                for method in (['forest','dyad','original'] if tag=='full' else ['matched']):
                    if method=='matched': w=t.wt
                    elif method=='original':w=weights(h).loc[t.index]
                    else:w=weights(t,method)
                    rows.append([k,tag,g,method,*partition(t,w)])
                if tag=='full' and g=='repeat':
                    for s,j in t.groupby('forest'):
                        z=t[t.forest!=s]
                        ww=weights(z)
                        sites.append([k,s,len(j),weights(j)@j.gain,(ww@z.gain)/(ww@z.ref)])
    cols=('k support group weighting forests dyads records mean_distance_pct share_close sd_distance_pct mean_gap '
          'between_forest_var within_forest_var base_mse base_center base_change fitted_mse fitted_center '
          'fitted_change mse_reduction delta_mse').split()
    r=pd.DataFrame(rows,columns=cols)
    baseline=pd.read_csv(out.parent/'v28/refit.csv')
    for tag,key in [('all','all'),('repeat','repeat_ge3')]:
        assert np.allclose(r.query('support=="full" and weighting=="forest" and group==@tag').mse_reduction,
                           baseline.query("unit==@key").mse_reduction)
    r.to_csv(out/'decomposition.csv',index=False)
    pd.DataFrame(sites,columns='k site records delta_mse reduction_without_site'.split()).to_csv(out/'sites.csv',index=False)
    print(r[(r.k==5)].round(3).to_string(index=False))
if __name__=='__main__':main()
