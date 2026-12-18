from pathlib import Path
import sys,sqlite3,itertools
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import raw,clean,z,rate
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
dig=pd.read_sql("select taxon_key,source_field,numeric_value from trait_source_values where match='exact_archive_key' and source='digits' and source_flag='ok'",db).pivot(index='taxon_key',columns='source_field',values='numeric_value')
base=(dig.LD3/dig.LD5).dropna()
ac=raw.query("method=='acoustic' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and landscape_id!='Greensboro'")
def write(d,name):
    d.to_csv(p/(name+'.csv'),float_format='%.8g')
t=pd.read_csv(p/'specimens.csv').dropna()
assert not t.duplicated(['table','col']).any()
t['d3']=t.MC3+t.P31+t.P32+t.P33
t['d5']=t.MC5+t.P51+t.P52
t['ratio']=t.d3/t.d5
s=t.groupby('species').agg(n=('ratio','size'),D3=('d3','mean'),D5=('d5','mean'),mean_ratio=('ratio','mean'),sd=('ratio','std'))
s['historical']=s.D3/s.D5
alias='dermanura_cinerea'
old=base.copy()
old[alias]=base['artibeus_cinereus']
s['old_or_synonym']=old
s['relative_difference']=s.historical/s.old_or_synonym-1
write(s,'audit')
new=s.historical.drop(old.index,errors='ignore')
main=pd.concat([old,new])
r=pd.read_csv(p/'ranges.txt',sep=' ').set_index('species')
r['proxy']=(r.D3lo+r.D3hi)/(r.D5lo+r.D5hi)
r['low']=r.D3lo/r.D5hi
r['high']=r.D3hi/r.D5lo
proxies=main.combine_first(r.proxy)
u=raw.groupby('taxon_key').agg(rows=('method','size'),binomial=('binomial_archive_key','max'))
for k,v in dict(capture_n=clean.taxon_key.value_counts(),acoustic_n=ac.taxon_key.value_counts(),original=base,linked=old,augmented=main,range_proxy=r.proxy,low=r.low,high=r.high).items():u[k]=v
u['status']=np.select([u.binomial.eq(0),u.original.notna(),u.linked.notna(),u.augmented.notna(),u.range_proxy.notna()],['nonbinomial','original','synonym','specimens','range_only'],'missing')
write(u,'inventory')
print(s.round(4).to_string(),u.groupby('status').agg({'rows':['size','sum']}))
print('n',len(t),len(clean),len(ac))
results=[];blocks=[]
def compare(d,method):
    d=d.copy()
    d['upper']=rate(d.upper_count,d.count_total,d.effort_ratio)
    a=d[['landscape_id','panel_id','taxon_key','upper']]
    a=a.merge(a,on=['panel_id','landscape_id'],suffixes=['','_b'])
    a=a[a.taxon_key<a.taxon_key_b].copy()
    i,j=a.taxon_key,a.taxon_key_b
    y=np.sign(a.upper-a.upper_b)
    def run(label,v,vs=None,robust=False):
        x=i.map(v)-j.map(v)
        ok=x.notna()
        if vs is not None:ok &= ~i.isin(vs.index)|~j.isin(vs.index)
        if robust:
            l=main.combine_first(r.low);h=main.combine_first(r.high)
            ok &= (i.map(l)>j.map(h))|(i.map(h)<j.map(l))
        b=a[ok].copy()
        b['score']=(.5+.5*np.sign(x)*y)[ok]
        f=b.groupby(['landscape_id','panel_id']).score.mean().groupby(level=0).mean()
        results.append([method,label,d.taxon_key.isin(v.index).sum(),d[d.taxon_key.isin(v.index)].taxon_key.nunique(),len(b),b.panel_id.nunique(),len(f),b.score.mean(),f.mean()])
        blocks.extend([[method,label,k,val] for k,val in f.items()])
        return b
    run('original',base);run('with_synonym',old);run('augmented',main)
    b=run('added_only',main,old)
    run('added_without_lituratus',main.drop('artibeus_lituratus'),old)
    run('added_mean_individual_ratio',old.combine_first(s.mean_ratio),old)
    run('historical_including_alias',base.combine_first(s.historical),base)
    run('range_inclusive',proxies);run('range_added_only',proxies,main)
    run('range_added_disjoint',proxies,main,True)
    if b.empty:return
    keys=sorted((set(b.taxon_key)|set(b.taxon_key_b))&set(new.index))
    for key in keys:run('omit_'+key,main.drop(key),old)
    # Conditional randomization, redistributing only the newly measured labels.
    mat=np.array(list(itertools.permutations(new[keys].values)))
    def values(k):
        return np.column_stack([mat[:,keys.index(z)] if z in keys else np.full(len(mat),old[z]) for z in k])
    scores=.5+.5*np.sign(values(b.taxon_key)-values(b.taxon_key_b))*np.sign((b.upper-b.upper_b).values)
    w=1/b.groupby('panel_id').panel_id.transform('size')/b.groupby('landscape_id').panel_id.transform('nunique')/b.landscape_id.nunique()
    perm=scores@w.values
    print(method,keys,len(perm),perm[0],perm.mean(),(perm>=perm[0]-1e-10).mean())
    write(pd.DataFrame({'forest_accuracy':perm}),method+'_permutation')
    write(b.reset_index(drop=True),method+'_added')
compare(clean,'capture');compare(ac,'acoustic')
res=pd.DataFrame(results,columns='method scenario rows_in_pool keys_in_pool pairs panels forests pooled balanced'.split())
print(res.round(4).to_string(index=False))
write(res,'scores')
write(pd.DataFrame(blocks,columns='method scenario forest accuracy'.split()),'forest')
sys.path.insert(0,str(p.parent/'v38'))
from run import build,select
rng=np.random.default_rng(411218)
m=[]
for method,d in [('capture',clean),('acoustic',ac)]:
    b=build(d)
    for cut in [5,10]:
        f,g,_=select(b,d,cut,'none')
        for label,v in [('original',base),('linked',old),('augmented',main),('without_lituratus',main.drop('artibeus_lituratus')),('only_new_plus_original',base.combine_first(new)),('ranges',proxies)]:
            h=g.assign(ratio=v).dropna(subset=['ratio'])
            if len(h)<8 or h.genus.nunique()<5: continue
            y=h.excess.values
            x=np.log(h.ratio.values)
            Z=np.column_stack([np.ones(len(y)),h.edge])
            Q=np.eye(len(y))-Z@np.linalg.pinv(Z)
            a=Q@x
            res=Q@y
            cor=(a@res)/np.sqrt((a@a)*(res@res))
            X=rng.permuted(np.tile(x,(19999,1)),axis=1)@Q
            sim=X@res/np.sqrt((X*X).sum(axis=1)*(res@res))
            def rmse(M):
                pred=np.zeros(len(y))
                for genus in h.genus.unique():
                    test=h.genus.values==genus
                    pred[test]=M[test]@np.linalg.lstsq(M[~test],y[~test],rcond=None)[0]
                return np.sqrt(np.mean((pred-y)**2))
            m.append([method,cut,label,len(y),h.genus.nunique(),a@y/(a@a)*x.std(ddof=1),cor,(1+(np.abs(sim)>=abs(cor)-1e-10).sum())/20000,rmse(Z),rmse(np.column_stack([Z,x]))])
m=pd.DataFrame(m,columns='method cut scenario n genera slope_sd partial_r p rmse0 rmse1'.split())
print(m.round(4))
write(m,'variation')
paired=pd.DataFrame(blocks,columns='method scenario forest accuracy'.split()).query("method=='capture'").pivot(index='forest',columns='scenario',values='accuracy')[['original','with_synonym','augmented']].dropna()
print(len(paired),paired.mean())
b=pd.read_csv(p/'capture_added.csv')
keys=sorted((set(b.taxon_key)|set(b.taxon_key_b))&set(new.index))
draws={}
for k in keys:
    a=t.loc[t.species==k,['d3','d5']].values
    vals=a[rng.integers(len(a),size=(5000,len(a)))].sum(axis=1)
    draws[k]=vals[:,0]/vals[:,1]
def sample(col):return np.column_stack([draws[k] if k in draws else np.full(5000,old[k]) for k in col])
w=1/b.groupby('panel_id').panel_id.transform('size')/b.groupby('landscape_id').panel_id.transform('nunique')/b.landscape_id.nunique()
zscore=.5+.5*np.sign(sample(b.taxon_key)-sample(b.taxon_key_b))*np.sign((b.upper-b.upper_b).values)
print('resample',np.quantile(zscore@w,[.025,.5,.975]))
assert len(u)==208 and len(new)==7 and len(t)==59 and len(b)==216
assert u.rows.sum()+raw.taxon_key.isna().sum()==729
