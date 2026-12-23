"""Retrospective v24. python run.py path/to/integrated_v24.sqlite"""
import sqlite3,sys,itertools as it
import numpy as np,pandas as pd
from scipy.stats import binomtest
c=sqlite3.connect('file:'+sys.argv[1]+'?mode=ro',uri=True)
def sql(q):return pd.read_sql(q,c)
raw=sql("""select landscape_id f,method m,panel_id p,concept_key s,taxon_key t,concept_rule rule,layer_rank z,count n,effort e
from int_default_frame_v9 where tier='A'""")
assert raw.f.nunique()==31 and len(raw)==1554
env=sql("""select landscape_id f, max(canopy_m) canopy,max(wood_fraction) wood,max(foliage_centroid_m) centroid,max(low_0_10_fraction) low,max(pavd_integral) pavd from forest_environment_sources group by 1""").set_index('f')
def prep(d,n,mode):
 d=d.copy()
 if mode=='literal':d.s=d.t
 if mode=='mdd':d=d[d.rule.str.startswith('mdd',na=False)]
 if mode=='pooled':d=d[(d.f!='Madre_Selva')|(d.p=='pooled')]
 d=d[d.s.str.fullmatch('[a-z]+_[a-z]+',na=False)&~d.s.str.endswith(('_sp','_spp'),na=False)]
 k=['m','f','p','s']
 d=d[~d.duplicated(k+['z'],False)]
 a=d.pivot(index=k,columns='z',values=['n','e']).dropna()
 l,u,el,eu=[a[x,z] for x,z in [('n',0),('n',1),('e',0),('e',1)]]
 assert (el.gt(0)&eu.gt(0)&l.ge(0)&u.ge(0)).all()
 q=(u/eu)/(u/eu+l/el)
 log=np.log((u+.5)/(l+.5)*el/eu)
 return pd.DataFrame(dict(q=q,y=log,n=l+u,u=u,r=eu/el))[l+u>=n].reset_index()
d=prep(raw,5,'pooled').query("m=='capture'")
d[['f','p','s','n','u','r']].to_csv('expanded.csv',index=False)
