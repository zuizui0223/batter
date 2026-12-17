from pathlib import Path
import sys,sqlite3,itertools
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parents[1]/'v29'))
from samples import amana,tai,z,raw
con=sqlite3.connect(':memory:')
con.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
wl=pd.read_sql("select taxon_key,numeric_value from trait_source_values where source='conenna' and source_field='wing.loading' and match='exact_archive_key'",con).set_index('taxon_key').numeric_value
keys=set(pd.read_sql("select distinct taxon_key from trait_source_values",con).taxon_key)
assert not set(tai()[0].index.str.lower().str.replace(' ','_')) & keys
d=amana()[0].copy()
d['loading']=wl
ar=raw.groupby('taxon_key').AR
assert ar.nunique().max()==1
d['AR']=ar.first()
s=pd.read_csv(out.parent/'rates/species.csv').query("cut==5 and site=='Amana'").set_index('key')
assert set(s.index)==set(d.index)
d['k']=s.k
d['upper']=100*(d.v-d.u)/264
d['lower']=100*(d.m-d.v-d.n+d.u)/880
d['share']=s.share1-s.share0
d['genus']=d.index.str.split('_').str[0]
np.testing.assert_allclose(d.upper,s.upper1-s.upper0,atol=1e-7)
d.to_csv(out/'data.csv',float_format='%.9g')
rows=[];pred=[]
for subset,mask in [('lower',d.k>0),('fruit80',(d.k>0)&(d.fruit>=80)),('all',d.k>=0),('cut10',(d.n>=10)&(d.m>=10)),('no_Carollia',(d.k>0)&(d.genus!='carollia')),('vouchers2',(d.k>0)&(d.vouchers>=2))]:
 for key in ['fruit','ratio','AR','loading']:
    if subset=='vouchers2' and key!='ratio':continue
    t=d[mask].dropna(subset=[key])
    if subset=='cut10':
        h=d[mask];a=h.u/h.n;b=h.v/h.m
        t=t.loc[[i for i in t.index if ((a>a[i])&(b>b[i])).any()]]
    if len(t)<4 or t[key].nunique()<2:continue
    x=t[key].to_numpy()
    if key!='fruit':x=np.log(x)
    for response in ['upper','lower','share']:
        y=t[response].to_numpy()
        xc=x-x.mean();yc=y-y.mean()
        r=xc@yc/(np.linalg.norm(xc)*np.linalg.norm(yc))
        p=np.nan
        if subset=='lower':
            sim=np.array(list(itertools.permutations(xc)))@yc
            p=(abs(sim)>=abs(xc@yc)-1e-10).mean()
        for block in ['species','genus']:
            g=t.index.to_numpy() if block=='species' else t.genus.to_numpy()
            base=np.zeros(len(t));fit=base.copy();ols=base.copy()
            for v in np.unique(g):
                test=g==v
                u=x[~test];w=y[~test];mu=w.mean()
                base[test]=mu
                centered=u-u.mean()
                slope=centered@(w-mu)/(centered@centered) if np.ptp(u)>0 else 0
                ols[test]=mu+(x[test]-u.mean())*slope
                fit[test]=(ols[test]+mu)/2
            rm=lambda a:np.mean((y-a)**2)**.5
            rows.append([subset,key,response,block,len(t),len(set(g)),r,p,rm(base),rm(ols),rm(fit),1-rm(ols)/rm(base)])
            if subset=='lower' and response=='upper':
                pred.extend(zip([key]*len(t),[block]*len(t),t.index,y,base,ols,fit))
for name,data,cols in [('summary',rows,'subset trait response block n folds r p_abs rmse_mean rmse_ols rmse_half relative_rmse_drop'),('heldout',pred,'trait block species observed mean ols half')]:
    pd.DataFrame(data,columns=cols.split()).to_csv(out/(name+'.csv'),index=False,float_format='%.9g')
joint=[]
for scale in [1,.8,1.2]:
 for traits in [['fruit'],['ratio'],['fruit','ratio']]:
    t=d[d.k>0].dropna(subset=traits)
    X=np.column_stack([t[k] if k=='fruit' else np.log(t[k]) for k in traits])
    y=(t.v/scale-t.u).values*100/264
    for group in [t.index.to_numpy(),t.genus.to_numpy()]:
        fit=np.zeros(len(t));base=fit.copy()
        for v in set(group):
            i=group==v
            mu=X[~i].mean(0);sd=X[~i].std(0)
            Z=(X-mu)/np.where(sd>0,sd,1)
            base[i]=y[~i].mean()
            beta=np.linalg.solve(Z[~i].T@Z[~i]+sum(~i)*np.eye(len(traits)),Z[~i].T@(y[~i]-base[i][0]))
            fit[i]=base[i]+Z[i]@beta
        joint.append([scale,'+'.join(traits),len(t),len(set(group)),np.mean((base-y)**2)**.5,np.mean((fit-y)**2)**.5])
pd.DataFrame(joint,columns='scale traits n folds baseline ridge'.split()).to_csv(out/'ridge.csv',index=False,float_format='%.9g')
