from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd,base64,io,zipfile
o=Path(__file__).resolve().parent
z=o.parent/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))).open('pair_decisions_v09.csv'))
b=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and diet_complete==1")
summary=pd.read_csv(o/'summary.csv')
results=[];drop=[]
for threshold in [5,10]:
    rows=[]
    for p,g in b[b.count_total>=threshold].groupby('panel_id'):
        if len(g)<3:continue
        diet=g.filter(regex='^det_').to_numpy()
        z=100*g.upper_count.values/(g.upper_count.values+g.lower_count.values*g.effort_ratio.values)
        for i,j in combinations(range(len(g)),2):
            common=np.minimum(diet[i],diet[j])
            if common.sum()<70:continue
            hit=(np.minimum(common,diet).sum(axis=1)>=70).sum()-2
            x,y=sorted([g.taxon_key.iloc[i],g.taxon_key.iloc[j]])
            rows.append([x,y,x+'|'+y,p,g.landscape_id.iloc[0],hit/(len(g)-2),abs(z[i]-z[j]),1/g.count_total.iloc[i]+1/g.count_total.iloc[j]])
    d=pd.DataFrame(rows,columns='a b pair panel forest share gap inv'.split())
    def fit(d):
        h=d[d.groupby('pair').forest.transform('nunique')>=2].copy()
        weights=1/h.groupby('pair').forest.transform('nunique')/h.groupby(['pair','forest']).panel.transform('size')
        design=pd.get_dummies(h[['share','pair','panel','inv']],dtype=float)
        if np.linalg.matrix_rank(design.values)==np.linalg.matrix_rank(design.values[:,1:]):return h,np.nan
        estimate=np.linalg.lstsq(design.values*np.sqrt(weights.values[:,None]),h.gap*np.sqrt(weights),rcond=None)[0][0]*.1
        return h,estimate
    h,est=fit(d)
    assert np.isclose(est,summary.query('focal==@threshold and context==@threshold and overlap==70').share_10pp.iloc[0])
    for f in h.forest.unique():
        sub,val=fit(h[h.forest!=f])
        drop.append([threshold,f,val])
    other=h[h.groupby('pair').share.transform('nunique')>1]
    _,est2=fit(other)
    results.append([threshold,len(h),h.forest.nunique(),h.pair.nunique(),other.pair.nunique(),sum(h.groupby('pair').share.min()>0),sum(h.groupby('pair').share.max()==0),est,est2])
    if threshold==5:
        values={}
        for (x,y),t in h.groupby(['a','b']):
            for u in t[t.share>0].itertuples():
                for v in t[t.share==0].itertuples():
                    if u.forest!=v.forest:values[x,y,u.panel,v.panel]=u.gap-v.gap
        q=pd.read_csv(o/'comparisons.csv')
        assert len(values)==len(q)==24
        for u in q.itertuples():assert np.isclose(values[u.a,u.b,u.yes,u.no],u.delta)
r=pd.DataFrame(results,columns='cutoff rows forests pairs varying always never beta varying_beta'.split())
r.to_csv(o/'density.csv',index=False);print(r.to_string(index=False))
w=pd.DataFrame(drop,columns=['cutoff','omit','beta'])
w.to_csv(o/'density_deletion.csv',index=False);print(w.groupby('cutoff').beta.agg(['min','max']))
