from pathlib import Path
import sys,sqlite3
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
root=out.parent
sys.path.insert(0,str(root/'v27'))
from common import raw,clean,z
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
c=pd.read_sql('select landscape_id,lat,lon from forest_coordinate_candidates',db)
db.close()
c=c[c.landscape_id.isin(clean.landscape_id)].groupby('landscape_id')
assert (c.max()-c.min()).max().max()<1e-5
coord=np.radians(c.mean())
p=pd.read_csv(root/'v41/pairs.csv').dropna(subset=['diet']).copy()
a,b=[coord.reindex(p[k]).values.T for k in ['A','B']]
p['km']=12742*np.arcsin(np.sqrt(np.sin((a[0]-b[0])/2)**2+np.cos(a[0])*np.cos(b[0])*np.sin((a[1]-b[1])/2)**2))
p['geo']=np.log1p(p.km)
d=raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>0")
C=d[d.panel_id.isin(clean.panel_id)].pivot_table(index='landscape_id',columns='taxon_key',values='count_total',aggfunc='sum',fill_value=0)
known=raw[raw.diet_complete==1].taxon_key.unique()
for sp,g in p.groupby('species'):
    h=C.drop(columns=sp)
    p.loc[g.index,'size']=abs(np.log(h.sum(axis=1)[g.A].values/h.sum(axis=1)[g.B].values))
    h=h.loc[:,h.columns.isin(known)]
    v=h.div(h.sum(axis=1),axis=0)
    p.loc[g.index,'known']=abs(v.loc[g.A].values-v.loc[g.B].values).sum(axis=1)/2
for cut,g in p.groupby('cut'):
    q=clean[clean.count_total>=cut].groupby(['taxon_key','landscape_id'])
    for j in g.itertuples():
        l,r=[q.get_group((j.species,k)) for k in [j.A,j.B]]
        assert len(l)*len(r)==j.panels
        for name,field in [('ratio','effort_ratio'),('absolute','total')]:
            def values(t):
                return np.log((t.lower_effort_m2h+t.upper_effort_m2h if field=='total' else t[field]).values)
            p.loc[j.Index,name]=abs(values(l)[:,None]-values(r)).mean()
def eligible(g):return g[g.groupby('species').species.transform('size')>=3].copy()
def names(g):return sorted(set(g.A)|set(g.B))
def solve(g,cols,te=None):
    H=pd.get_dummies(g.species,dtype=float)
    X=np.c_[H,g[cols]]
    w=1/np.sqrt(g.groupby('species').species.transform('size').values)
    B,_,rank,_=np.linalg.lstsq(X*w[:,None],g.excess.values*w,rcond=None)
    assert rank==len(B),(cut,label,cols,rank,len(B),len(g))
    if te is None:return B[-1]/10
    assert set(te.species)<=set(g.species)
    pred=np.c_[pd.get_dummies(te.species,dtype=float).reindex(columns=H.columns,fill_value=0),te[cols]]@B
    return B[-1]/10,abs(te.excess-pred).groupby(te.species).mean().mean()
ab=[];res=[];fold=[];fixed=[];coverage=[]
for cut,base in p.groupby('cut'):
    old=pd.read_csv(root/'v41/common.csv').query("metric=='diet' and cut==@cut").iloc[0]
    assert np.isclose(solve(eligible(base),['diet']),old.slope)
    main=['geo','canopy_m','ratio']
    for label,cols in [('main',main),('linear',['km','canopy_m','ratio']),('matched',main),('gedi',main+['spread_m']),('size',main+['size']),('known',main+['known']),('no_structure',['geo','ratio']),('absolute',main+['absolute'])]:
        g=eligible(base.dropna(subset=cols+(['spread_m'] if label=='matched' else [])))
        coverage.append([cut,label,len(names(g)),g.species.nunique(),len(g)])
        if len(g)<g.species.nunique()+len(cols)+2:continue
        if label=='absolute':
            ab.append([cut,len(g),solve(g,cols+['diet'])])
            continue
        for metric in (['diet','bray'] if label=='main' else ['diet']):
            slopes=[];before=[];after=[]
            for forest in names(g):
                mask=(g.A==forest)|(g.B==forest)
                tr=g[~mask];te=g[mask]
                assert forest not in names(tr)
                _,e=solve(tr,cols,te)
                b,f=solve(tr,cols+[metric],te)
                slopes.append(b);before.append(e);after.append(f)
                fold.append([cut,label,metric,forest,b,e,f,e-f])
            gain=np.subtract(before,after)
            res.append([cut,label,metric,len(names(g)),g.species.nunique(),len(g),solve(g,[metric]),solve(g,cols+[metric]),min(slopes),max(slopes),np.mean(before),np.mean(after),gain.mean(),sum(gain>0)])
    for label,g in [('all',eligible(base)),('main',eligible(base.dropna(subset=main)))]:
        g['pair']=g.A+'|'+g.B
        for omit in ['none']+names(g):
            t=g[(g.A!=omit)&(g.B!=omit)]
            w=1/np.sqrt(t.groupby('species').species.transform('size').values)
            H=np.c_[pd.get_dummies(t.species,dtype=float),pd.get_dummies(t.pair,dtype=float)]*w[:,None]
            Z=t[['diet','known','excess']].values*w[:,None]
            R=Z-H@np.linalg.lstsq(H,Z,rcond=None)[0]
            for k in [1,2]:
                B=np.linalg.lstsq(R[:,:k],R[:,2],rcond=None)[0]
                fixed.append([cut,label,omit,k==2,t.pair.nunique(),int((t.groupby('pair').size()>1).sum()),B[0]/10])
for name,rows,cols in [('absolute',ab,'cut rows slope'),('coverage',coverage,'cut model forests species rows'),('results',res,'cut model metric forests species rows unadjusted adjusted min max before after gain wins'),('folds',fold,'cut model metric forest slope before after gain'),('fixed',fixed,'cut model omit control_known pairs multi slope')]:
    t=pd.DataFrame(rows,columns=cols.split())
    t.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
    if name=='results':print(t.round(3).to_string(index=False))
    if name=='fixed':print(t[t.omit=='none'].round(3).to_string(index=False))
p.to_csv(out/'pairs.csv',index=False,float_format='%.10g')
