"""Matched dyad changes. Run from any location in batter."""
import numpy as np,pandas as pd,zipfile,io,base64
from itertools import combinations
from collections import defaultdict
from pathlib import Path
from scipy.special import expit

out=Path(__file__).resolve().parent
source=out.parent/'prospective/bat_vertical_db/consolidation'
raw=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode((source/'v13/frozen_inputs.zip.b64').read_bytes()))).open('pair_decisions_v09.csv'))
base=raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5").copy()
assert len(base)==301 and not base.duplicated(['panel_id','taxon_key']).any()
assert (base.upper_count+base.lower_count==base.count_total).all()
core=set(pd.read_csv(source/'v15/readback/reference_row_predictions.csv').pair_id)
assert len(core)==109 and core<=set(base.pair_id)
summ=[];drops=[];coverage=[];levels=[]
def build(cut,coreonly=False,context5=False):
    data=base[base.count_total>=cut].reset_index(drop=True)
    context=base if context5 else data
    groups=context.groupby('panel_id').taxon_key.apply(set).to_dict()
    focal=data[data.pair_id.isin(core)] if coreonly else data
    dyads=defaultdict(list)
    for panel,g in focal.groupby('panel_id'):
        for i,j in combinations(g.sort_values('taxon_key').index,2):
            dyads[data.taxon_key[i],data.taxon_key[j]].append((panel,data.landscape_id[i],i,j))
    rows=[]
    for (x,y),obs in dyads.items():
        for (p,f,i,j),(q,g,k,l) in combinations(obs,2):
            if f==g:continue
            a=groups[p]-{x,y};b=groups[q]-{x,y}
            if not a or not b:continue
            common=len(a&b);m=min(len(a),len(b))
            rows.append([x,y,x+'|'+y,p,q,f,g,'|'.join(sorted([f,g])),i,j,k,l,1-common/len(a|b),1-common/m,abs(np.log(len(a)/len(b)))])
    df=pd.DataFrame(rows,columns='x y pair p q f g link i j k l jac simpson richness'.split())
    return data,df
def eligible(df):
    occ=pd.concat([df[['pair',c]].rename(columns={c:'site'}) for c in ['f','g']]).groupby('pair').site.nunique()
    return df[df.pair.isin(occ[occ>=3].index)].copy()
def fit(df,balanced=False,adjust=False):
    # weighted within-dyad regression; uninformative dyads drop out by centering
    w=1/df.groupby(['pair','link']).jac.transform('size')
    w/=df.groupby('link' if balanced else 'pair')['pair' if balanced else 'link'].transform('nunique')
    w=w.to_numpy()
    code=pd.factorize(df.pair)[0]
    def center(x):return x-(np.bincount(code,w*x)/np.bincount(code,w))[code]
    x=center(df.jac.to_numpy())
    if adjust:
        z=np.column_stack([center(df[c].to_numpy()) for c in ['richness','effdiff','invn']])
        x-=z@np.linalg.lstsq(z*np.sqrt(w[:,None]),x*np.sqrt(w),rcond=None)[0]
    return w*x/(x@(w*x))*.1
def values(d,r):
    n=d.count_total.values;u=d.upper_count.values
    for name,z in [('gap',100*u/(u+r*(n-u))),('raw',100*u/n),('odds',np.log((u+.5)/(n-u+.5))-np.log(r))]:
        yield name,z
def change(z,idx,signed=False):
    i,j,k,l=idx
    a=z[...,i]-z[...,j];b=z[...,k]-z[...,l]
    return abs(a-b) if signed else abs(abs(a)-abs(b))
def simulate(d,idx,w,r,rho,mw):
    # Common species intercept with effort offset and fixed N across all panels.
    code=pd.factorize(d.taxon_key)[0];n=d.count_total.values.astype(int)
    hi=np.full(max(code)+1,18.);lo=-hi
    for _ in range(60):
        mid=(hi+lo)/2
        diff=np.bincount(code,n*expit(mid[code]+np.log(r))-d.upper_count.values)
        hi=np.where(diff>0,mid,hi);lo=np.where(diff>0,lo,mid)
    prob=expit(mid[code]+np.log(r)).clip(1e-6,1-1e-6)
    rng=np.random.default_rng(20261216)
    sims=[];means=[]
    for _ in range(40):
        pr=rng.beta(prob*(1/rho-1),(1-prob)*(1/rho-1),(125,len(n))) if rho else prob
        u=rng.binomial(n,pr,(125,len(n)))
        deltas=change(100*u/(u+r*(n-u)),idx)
        sims.extend(deltas@w);means.extend(deltas@mw)
    levels.append([label,rho,mw@h.gap,np.mean(means),*np.quantile(means,[.025,.975])])
    return [np.mean(sims),*np.quantile(sims,[.025,.975])]
for label,cut,only,keep in [('all5',5,False,False),('all10',10,False,False),('all10_context5',10,False,True),('core109',5,True,False)]:
    d,b=build(cut,only,keep)
    h=eligible(b)
    fs=sorted(set(h.f)|set(h.g));sp=sorted(set(h.x)|set(h.y))
    coverage.append([label,b.pair.nunique(),len(b),h.pair.nunique(),len(h),len(fs),len(sp),h.link.nunique(),sum(h.groupby('pair').jac.nunique()>1)])
    idx=h[['i','j','k','l']].values.T
    i,j,k,l=idx
    r=d.effort_ratio.values.copy()
    h['invn']=(1/d.count_total.values[idx]).sum(0)
    h['effdiff']=abs(np.log(r[i]/r[k]))
    for name,z in values(d,r):h[name]=change(z,idx)
    h['signed']=change(next(values(d,r))[1],idx,True)
    ab=h.copy();ab['jac']=ab.simpson
    w=fit(h)
    assert abs(w@h.jac-.1)<1e-8 and abs(w.sum())<1e-8
    for unit,keys in [('forest',fs),('species',sp)]:
        for key in keys:
            t=eligible(h[(h.f!=key)&(h.g!=key)] if unit=='forest' else h[(h.x!=key)&(h.y!=key)])
            drops.append([label,unit,key,t.pair.nunique(),fit(t)@t.gap])
    rr=[]
    for alt in [5/7,1]:
        ra=np.where(d.landscape_id=='Guaribas_SEMA3',alt,r)
        rr.append(w@change(next(values(d,ra))[1],idx))
    mw=(1/h.groupby(['pair','link']).jac.transform('size')/h.groupby('pair').link.transform('nunique')/h.pair.nunique()).values
    assert np.isclose(mw.sum(),1)
    summ.append([label,w@h.gap,fit(h,True)@h.gap,fit(h,adjust=True)@h.gap,fit(ab)@h.gap,w@h.raw,w@h.odds,w@h.signed,*rr,*simulate(d,idx,w,r,0,mw),*simulate(d,idx,w,r,.144,mw)])
    h['weight_slope']=w
    h.drop(columns=['i','j','k','l']).to_csv(out/(label+'.csv'),index=False)
for file,rows,cols in [('levels',levels,'set rho observed nullmean nulllo nullhi'),('coverage',coverage,'set repeated_pair_n comparisons focal_pair_n focal_comparisons forests species forest_links varying'),('summary',summ,'set beta by_link adjusted simpson raw logodds signed guaribas57 guaribas1 binmean binlo binhi bbmean bblo bbhi'),('deletions',drops,'set unit key n beta')]:
    table=pd.DataFrame(rows,columns=cols.split());table.to_csv(out/(file+'.csv'),index=False)
    print(table.groupby(['set','unit']).beta.agg(['min','max']) if file=='deletions' else table.round(3).to_string(index=False))
