from pathlib import Path
import hashlib, numpy as np,pandas as pd
P=Path(__file__).resolve().parent;R=P.parents[1]
for l in (P/'PARENT_SHA256SUMS').read_text().splitlines():
 h,f=l.split('  ',1);assert hashlib.sha256((R/f).read_bytes()).hexdigest()==h
d=pd.read_csv(P/'vertical_profiles.csv'); assert not d.duplicated(['method','forest','bat']).any();assert d.y.between(0,1).all() and d.n.ge(5).all()
a=pd.read_csv(P/'macro_dyads.csv');assert not a.duplicated(['method','forest','guild','bat1','bat2']).any();assert np.allclose(a.height_sep,abs(a.y1-a.y2)) and a.food_sep.between(0,1).all()
f=pd.read_csv(P/'macro_summary.csv');x=f.query("method=='capture' and guild=='fruit'").iloc[0];assert x.forests==17 and x.positive_forests==15 and x.dyads==321
r=pd.read_csv(P/'resource_turnover_units.csv');assert len(r)==123 and (r.excess>0).sum()==118 and (r.lower+r.upper).sum()==44443;assert np.allclose(r.excess,r.turnover-r.null_mean)
s=pd.read_csv(P/'swiss_temporal_changes.csv'); assert s['plot'].nunique()==32 and len(s)==142 and not s.duplicated(['plot','guild_pair']).any()
assert len(pd.read_csv(P/'excluded_overlapping_panels.csv'))>0
print('PASS: parent checksums, paired keys, bounded ecological distances, fruit forest summary, resource turnover, same-plot year changes, overlap exclusions')
