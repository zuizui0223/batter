"""python3 check.py : species share without the mixed model - covariance of a species' within-forest deviation between forests, over the error-corrected variance"""
from run import *
d=S[(S.method=='capture')&(S.n>=5)].copy(); d=d[d.groupby('landscape_id').key.transform('size')>=8]; m=d.groupby('landscape_id').y.transform('size'); d['r']=(d.y-d.groupby('landscape_id').y.transform('mean'))*np.sqrt(m/(m-1)); c=[]; w=[]
for _,g in d.groupby('key'):
    k=len(g)
    if k>1: r=g.r.values; c.append((r.sum()**2-(r**2).sum())/(k*(k-1))); w.append(k-1)
cov=np.average(c,weights=w); u=d[d.groupby('key').key.transform('size')>1]; tot=(u.r**2).mean()-u.v.mean(); print('covariance',round(cov,3),'corrected variance',round(tot,3),'share',round(cov/tot,3))
