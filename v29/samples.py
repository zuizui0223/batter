"""Species-level data for the two independent contrasts. One forest per comparison."""
from pathlib import Path
import sys,sqlite3
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'v27'))
from common import clean,z,raw,rate
from scipy.stats import hypergeom
from itertools import combinations

def amana(cut=5):
    con=sqlite3.connect(':memory:')
    con.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
    q=pd.read_sql("SELECT panel_id,taxon_original,layer,count FROM native_observations WHERE view_id='amana_capture_annex' AND panel_id IN ('tf_dry','tf_wet')",con)
    t=pd.read_sql("SELECT taxon_key,source_field,numeric_value FROM trait_source_values WHERE source='digits' and source_flag='ok' and match='exact_archive_key'",con)
    con.close()
    zt=t.pivot(index='taxon_key',columns='source_field',values='numeric_value')
    m=q.pivot(index='taxon_original',columns=['panel_id','layer'],values='count').astype(int)
    assert m.shape==(60,4) and m.tf_dry.high.sum()==49 and m.tf_wet.high.sum()==88
    m.index=m.index.str.lower().str.replace(' ','_',regex=False)
    counts=pd.DataFrame(dict(n=m.tf_dry.sum(axis=1),u=m.tf_dry.high,m=m.tf_wet.sum(axis=1),v=m.tf_wet.high))
    d=counts.loc[(counts.n>=cut)&(counts.m>=cut)].copy()
    diet=raw.loc[raw.diet_complete==1,['taxon_key','det_fruit']].drop_duplicates().set_index('taxon_key')
    assert diet.index.is_unique
    d['fruit']=diet.det_fruit
    d['ratio']=zt.LD3/zt.LD5
    d['vouchers']=zt.n
    b=clean[(clean.landscape_id!='Amana')&clean.taxon_key.isin(d.index)].copy()
    b['y']=rate(b.upper_count,b.count_total,b.effort_ratio)
    bysite=b.groupby(['taxon_key','landscape_id']).y.mean().groupby(level=0)
    d['outside_n']=bysite.size().reindex(d.index,fill_value=0)
    d['outside']=bysite.mean().where(bysite.size()>=2)
    assert d.index.is_unique
    return d,(.3,.3)

def tai(cut=5):
    # Henry et al. 2004, Table 1 p.24, DOI 10.1017/S0266467404006145.
    # Six taxa meeting >=5 records in both years. Original species labels.
    # Species, lower 1996, upper 1996, lower 1997, upper 1997.
    x=pd.DataFrame([
        ('Epomops buettikoferi',16,1,12,16),
        ('Hypsignathus monstrosus',41,30,13,18),
        ('Myonycteris torquata',11,53,27,183),
        ('Nanonycteris veldkampi',0,14,1,30),
        ('Scotonycteris ophiodon',1,4,0,12),
        ('Scotonycteris zenkeri',5,1,5,5)
    ],columns=['key','l','u','h','v']).set_index('key')
    assert x.sum().tolist()==[74,103,58,264]
    x['n']=x.l+x.u
    x['m']=x.h+x.v
    return x.loc[(x.n>=cut)&(x.m>=cut),['n','u','m','v']],(1080/972,1800.75/1201.25)

def metrics(d,r):
    return rate(d.u.values,d.n.values,r[0]),rate(d.v.values,d.m.values,r[1])
def pairdiff(y):
    i,j=np.triu_indices(y.shape[-1],1)
    return y[...,i]-y[...,j]
def width(y):
    return abs(pairdiff(y)).mean(axis=-1)

def equal_n(d,r):
    # Exact expected absolute pairwise gap after sampling without replacement
    # to the smaller total for each species, holding that period's offset.
    size=np.minimum(d.n,d.m)
    vals=[]
    for n,u,f in [(d.n,d.u,r[0]),(d.m,d.v,r[1])]:
        laws=[]
        for N,U,h in zip(n,u,size):
            k=np.arange(max(0,h-(N-U)),min(h,U)+1)
            p=hypergeom.pmf(k,N,U,h)
            assert abs(p.sum()-1)<1e-9
            laws.append((rate(k,h,f),p))
        vals.append(np.mean([p@abs(x[:,None]-y)@q for (x,p),(y,q) in combinations(laws,2)]))
    return vals
