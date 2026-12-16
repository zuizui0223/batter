"""Exact expectations under finite-sample thinning with fixed v28 predictions."""
import sys
from scipy.stats import hypergeom
import numpy as np
import pandas as pd
from analysis import load,weights,keys,out
sys.path.insert(0,str(out.parent/'v28'))
from support import b

def moments(t,k):
    r=t.panel.map(b.groupby('panel').effort_ratio.first()).to_numpy()[:,None]
    j=np.arange(k+1)
    y=100*j/(j+r*(k-j))
    p=[hypergeom.pmf(j,t['count_total_'+s].to_numpy()[:,None],
                     t['upper_count_'+s].to_numpy()[:,None],k) for s in ('hi','lo')]
    prob=p[0][:,:,None]*p[1][:,None,:]
    assert np.allclose(prob.sum(axis=(1,2)),1)
    gap=abs(y[:,:,None]-y[:,None,:])
    m=(prob*gap).sum(axis=(1,2))
    for col in ['mean','linear']:
        v=t[col].to_numpy()
        mse=(prob*(gap-v[:,None,None])**2).sum(axis=(1,2))
        assert np.allclose(mse,(prob*gap**2).sum(axis=(1,2))-2*m*v+v**2)
        yield mse

def main():
    h=load().query('cutoff==5 and repeat').copy()
    h['high']=h.nmin>=10
    j=h[h.groupby('panel').high.transform('nunique')==2]
    u=h[h.groupby(keys).high.transform('nunique')==2]
    rows=[]
    for design,t in [('all',h),('paired_panels',j),('paired_dyads',u)]:
        for flag,group in t.groupby('high'):
            for wt in (['forest','dyad'] if design=='all' else ['forest' if design=='paired_panels' else 'dyad']):
                w=weights(group,wt)
                for k in ([0,5,10] if flag else [0,5]):
                    base,fit=(group.ref,group.fit) if k==0 else moments(group,k)
                    a,b=w@base,w@fit
                    rows.append([design,flag,wt,k,group.forest.nunique(),len(group[keys].drop_duplicates()),len(group),
                                 a,b,1-b/a])
    r=pd.DataFrame(rows,columns='design high weight draw forests pairs records base_mse fitted_mse mse_reduction'.split())
    r.to_csv(out/'thinning.csv',index=False)
    print(r.round(4).to_string(index=False))
if __name__=='__main__':main()
