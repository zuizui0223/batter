from pathlib import Path
from itertools import combinations
import sys,sqlite3
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.special import gammaln,softmax
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import raw,clean,archive,rate,z
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
def get(source,flag):
    return pd.read_sql("select taxon_key,source_field,numeric_value from trait_source_values where match='exact_archive_key' and source=? and source_flag=?",db,params=(source,flag)).pivot(index='taxon_key',columns='source_field',values='numeric_value')
dig=get('digits','ok');func=get('functional','False');db.close()
traits=pd.concat([dig.LD3/dig.LD5,dig.FL,func.AR,func.WL_N_m2],axis=1)
traits.columns=['ratio','FL','AR','WL']
ac=raw.query("method=='acoustic' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and landscape_id!='Greensboro'")
def choose(n,i):return gammaln(n+1)-gammaln(i+1)-gammaln(n-i+1)
@lru_cache(None)
def expected(n,m,s,r,t):
    i=np.arange(max(0,s-m),min(s,n)+1)
    w=softmax(choose(n,i)+choose(m,s-i)+i*np.log(r/t))
    return w@abs(rate(i,n,r)-rate(s-i,m,t))
def build(d):
    d=d.copy()
    assert (d.upper_count+d.lower_count==d.count_total).all() and (d.upper_count%1==0).all()
    d['y']=rate(d.upper_count,d.count_total,d.effort_ratio)
    rows=[]
    for sp,g in d.groupby('taxon_key'):
        for a,b in combinations(g.sort_values('panel_id').itertuples(),2):
            if a.landscape_id==b.landscape_id: continue
            e=expected(a.count_total,b.count_total,a.upper_count+b.upper_count,a.effort_ratio,b.effort_ratio)
            x=abs(a.y-b.y)
            rows.append((sp,a.landscape_id,b.landscape_id,a.panel_id,b.panel_id,a.y,b.y,x,e,x-e))
    return pd.DataFrame(rows,columns='species f1 f2 p q y1 y2 diff noise excess'.split())
def select(base,d,cut,drop):
    g=d[(d.count_total>=cut)&(d.landscape_id!=drop)].copy()
    g['y']=rate(g.upper_count,g.count_total,g.effort_ratio)
    keep=set(zip(g.taxon_key,g.panel_id))
    f=base[[ (a.species,a.p) in keep and (a.species,a.q) in keep for a in base.itertuples()]].copy()
    pos=g.groupby(['taxon_key','landscape_id']).y.mean()
    total=pos.groupby(level=0).sum()
    number=pos.groupby(level=0).size()
    f['refs']=f.species.map(number)-2
    f['ref']=[(total[r.species]-pos[r.species,r.f1]-pos[r.species,r.f2])/r.refs if r.refs else np.nan for r in f.itertuples()]
    f['side']=np.where(f.ref>50+1e-8,'upper',np.where(f.ref<50-1e-8,'lower','unassigned'))
    f['edge']=abs(f.ref-50)
    f['block']=f.p+'::'+f.q
    agg=f.groupby(['species','f1','f2'])[['diff','noise','excess']].mean().groupby(level=0).mean()
    agg['sites']=number
    agg['position']=pos.groupby(level=0).mean()
    agg['edge']=abs(agg.position-50)
    agg['genus']=agg.index.str.split('_').str[0]
    return f,agg.join(traits),g
def wt(f):
    w=1/f.groupby(['species','f1','f2']).species.transform('size')
    return (w/w.groupby(f.species).transform('sum')).values
def compare(d,minimum):
    f=d[(d.refs>=minimum)&(d.side!='unassigned')].copy()
    if f.empty:return dict(species=0)
    w=wt(f)
    outp=dict(species=f.species.nunique(),switchers=(f.groupby('species').side.nunique()>1).sum(),forests=len(set(f.f1)|set(f.f2)),rows=len(f))
    for name in ['upper','lower']:
        m=f.side.eq(name)
        outp[name]=f[m].species.nunique()
        if m.any():
            for k in ['diff','noise','excess','edge']:
                outp[name+'_'+k]=np.average(f.loc[m,k],weights=w[m])
    if f.side.nunique()<2:return outp
    outp['delta']=outp['upper_excess']-outp['lower_excess']
    outp['shared_blocks']=(f.groupby('block').side.nunique()==2).sum()
    for key,z0 in [('edge_adj',f[['edge']].values),('block_adj',pd.get_dummies(f.block,dtype=float).values),('both_adj',np.column_stack([f.edge,pd.get_dummies(f.block,dtype=float)]))]:
        X=np.column_stack([np.ones(len(f)),z0])*np.sqrt(w[:,None])
        x=f.side.eq('upper').values*np.sqrt(w)
        r=x-X@np.linalg.lstsq(X,x,rcond=None)[0]
        if r@r>1e-8:outp[key]=(r*np.sqrt(w))@f.excess/(r@r)
    return outp
def save(name,rows):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
if __name__=='__main__':
    counts=[];results=[];allsp=[];allcomp=[]
    for method,d in [('capture',clean),('acoustic',ac),('archive',archive)]:
        base=build(d)
        for cut in [5,10]:
            for drop in ['none']+ (sorted(d.landscape_id.unique()) if method=='capture' else []):
                f,t,g=select(base,d,cut,drop)
                meta=dict(method=method,cut=cut,omit=drop)
                for minimum in [2,1]:
                    results.append({**meta,'minimum':minimum,**compare(f,minimum)})
                if drop=='none':
                    allsp.append(t.reset_index().assign(**meta))
                    counts.append(dict(**meta,panels=g.panel_id.nunique(),forests=g.landscape_id.nunique(),eligible=g.taxon_key.nunique(),repeat=len(t),repeat_sites=len(set(f.f1)|set(f.f2)),**t[traits.columns].count().to_dict()))
                    if cut==5 and method!='archive':allcomp.append(f.assign(method=method))
    save('coverage',counts);save('asymmetry',results);save('species',pd.concat(allsp));save('comparisons',pd.concat(allcomp))
