from pathlib import Path
import sys
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v38'))
from run import clean,traits
def prepare(cut,omit):
    g=clean[(clean.count_total>=cut)&(clean.landscape_id!=omit)&clean.taxon_key.isin(traits.WL.dropna().index)].copy()
    g=g[g.groupby('taxon_key').landscape_id.transform('nunique')>=2].sort_values(['taxon_key','landscape_id','panel_id'])
    if omit in ('myotis_nigricans','saccopteryx_bilineata'):g=g[g.taxon_key!=omit].copy()
    if omit=="low2":g=g[~g.taxon_key.isin(["saccopteryx_bilineata","myotis_nigricans"])].copy()
    x=np.log(traits.WL.reindex(g.taxon_key.unique()))
    g['x']=g.taxon_key.map((x-x.mean())/x.std())
    g['WL']=g.taxon_key.map(traits.WL)
    for k,c in [('i','taxon_key'),('j','landscape_id')]:g[k]=pd.factorize(g[c],sort=True)[0]
    g['cell']=g.groupby(['i','j']).ngroup()
    return g[['i','j','cell','x','upper_count','count_total','effort_ratio','taxon_key','landscape_id','panel_id','WL']]
if __name__=='__main__':
    for k,cut,omit in [('main',5,''),('ten',10,''),('omit',5,'Amana'),('low2',5,'low2'),('noM',5,'myotis_nigricans'),('noS',5,'saccopteryx_bilineata')]:
        g=prepare(cut,omit)
        print(k,len(g),g.i.nunique(),g.j.nunique(),g.cell.nunique())
        g.to_csv(out/(k+'.csv'),index=False)
