"""Verify the v26 fixed rule from raw counts, compare count-balanced expectations."""
from pathlib import Path
import base64,io,sys,zipfile
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

out=Path(__file__).resolve().parent
root=Path(sys.argv[1] if len(sys.argv)>1 else out.parent)
p=root/'prospective'
with zipfile.ZipFile(io.BytesIO(base64.b64decode((p/'bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64').read_bytes()))) as z:
    raw=pd.read_csv(z.open('pair_decisions_v09.csv'))
q=p/'macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence'
bones=pd.read_csv(q/'castillo2020_table1_means.csv',index_col='species')
bones=bones[bones.flag=='ok']
b=raw[(raw.method=='capture') & raw.paired_counts_known.eq(1)&raw.binomial_archive_key.eq(1)&raw.effort_ratio_consistent.eq(1)&(raw.effort_ratio>0)&raw.absolute_effort_ratio_conflict.eq(0)&raw.digit_unflagged.eq(1)&(raw.count_total>=5)&~raw.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])].copy()
b=b.join((bones.LD3/bones.LD5).rename('ratio'),on='taxon_key',how='inner',validate='m:1')
assert not b.duplicated(['panel_id','taxon_key']).any()
assert b.groupby('panel_id').effort_ratio.nunique().max()==1
assert np.all(b.upper_count+b.lower_count==b.count_total)
b=b.rename(columns={'landscape_id':'forest','panel_id':'panel','taxon_key':'taxon'})
b['y']=b.upper_count/(b.upper_count+b.effort_ratio*b.lower_count)
v=b[['forest','panel','taxon','ratio','y','upper_count','count_total']]
d=v.merge(v,on=['panel','forest'],suffixes=('_hi','_lo')).query("ratio_hi > ratio_lo").copy()
d['gap']=d.ratio_hi/d.ratio_lo
d['between']=d.taxon_hi.str.split('_').str[0]!=d.taxon_lo.str.split('_').str[0]
d['nmin']=d[['count_total_hi','count_total_lo']].min(axis=1)
d['nmax']=d[['count_total_hi','count_total_lo']].max(axis=1)
d['hit']=.5+.5*np.sign((d.y_hi-d.y_lo).round(12))
assert len(d)==sum(len(g)*(len(g)-1)//2 for _,g in b.groupby('panel'))
pairs=['taxon_hi','taxon_lo']
def aggregate(x,col='hit'):
    f=x.groupby(['forest','panel'])[col].mean().groupby(level=0).mean()
    g=x.groupby(pairs+['forest'])[col].mean().groupby(level=[0,1]).mean()
    return [len(set(x.taxon_hi)|set(x.taxon_lo)),len(f),len(g),len(x),f.mean(),g.mean(),x[col].mean(),x.nmin.median(),x.nmax.median()]
def fixed():
    non=d[d.hit!=.5]
    base=aggregate(non)
    assert base[:4]==[40,14,455,769] and np.allclose(base[4:6],[.6876648281237215,.7871428571428571])
    results=[]
    for threshold in (1.025,1.05,1.10):
        for label,y in [('all',non),('between',non[non.between]),('n10',non[non.nmin>=10]),('n10_between',non[(non.nmin>=10)&non.between])]:
            for mode,x in [('near',y[y.gap<=threshold]),('far',y[y.gap>threshold])]:
                results.append([threshold,label,mode,*aggregate(x)])
    a=pd.DataFrame(results,columns='ratio subset group taxa forests dyads comparisons equal_forest equal_dyad pooled med_smaller_count med_larger_count'.split())
    a.to_csv(out/'fixed_support.csv',index=False)
    print(a.round(4).to_string(index=False))

def balanced(k):
    x=d.loc[d.nmin>=k].copy()
    # Expected success with k draws per species without replacement.
    z=np.arange(k+1)[:,None]
    a,b=[hypergeom.pmf(z,x['count_total_'+tag].values,x['upper_count_'+tag].values,k) for tag in ['hi','lo']]
    assert np.allclose(a.sum(axis=0),1) and np.allclose(b.sum(axis=0),1)
    x['tie']=(a*b).sum(axis=0)
    x['wins']=(a[1:]*b.cumsum(axis=0)[:-1]).sum(axis=0)
    x['expected']=x.wins+.5*x.tie
    assert x.expected.between(-1e-10,1+1e-10).all()
    return x

def matched(x,threshold):
    a=x.assign(near=x.gap<=threshold)
    h=a.groupby(['forest','panel','near'],observed=True).agg(hit=('hit','mean'),expected=('expected','mean'),tie=('tie','mean'),n=('panel','size')).unstack().dropna()
    t=h.groupby(level=0).mean()
    rows=[len(t),len(h),int(h.n[True].sum()),int(h.n[False].sum())]
    for col in ['hit','expected','tie']:
        u=t[col]
        rows+=[u[True].mean(),u[False].mean(),(u[False]-u[True]).mean()]
    rows+=[sum(t.expected[False]>t.expected[True])]
    return rows

def report():
    primary=[]
    deletes=[]
    for k in [5,10]:
        x=balanced(k)
        for threshold in [1.025,1.05,1.10]:
            for name,y in [('all',x),('between',x[x.between])]:
                primary.append([k,threshold,name,*matched(y,threshold)])
                if threshold==1.05 and name=='all':
                    for unit in ['forest','taxon','genus']:
                        if unit=='forest':a=b=y.forest
                        elif unit=='taxon':a,b=y.taxon_hi,y.taxon_lo
                        else:a,b=y.taxon_hi.str.split('_').str[0],y.taxon_lo.str.split('_').str[0]
                        for v in sorted(set(a)|set(b)):
                            g=y[(a!=v)&(b!=v)]
                            deletes.append([k,unit,v,*matched(g,threshold)])
    cols='forests panels near_n far_n full_near full_far full_diff balanced_near balanced_far balanced_diff tie_near tie_far tie_diff positive_forests'.split()
    r=pd.DataFrame(primary,columns=['draw','ratio','subset']+cols)
    m=pd.DataFrame(deletes,columns=['draw','unit','omitted']+cols)
    r.to_csv(out/'support.csv',index=False)
    m.to_csv(out/'support_drop.csv',index=False)
    print(r.round(4).to_string(index=False))
    print(m.groupby(['draw','unit']).balanced_diff.agg(['min','max']))

if __name__=='__main__':
    fixed()
    report()
