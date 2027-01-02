from pathlib import Path
import numpy as np
import pandas as pd
import hashlib
root=Path(__file__).resolve().parent
for name,expected in [('joint/pairs.csv',484),('joint/matches.csv.gz',10035),('sdm/folds.csv',17*6*6*2)]:
 assert len(pd.read_csv(root/name))==expected,name
a=pd.read_csv(root/'joint/bands.csv',index_col=0)
assert list(a.n)==[45,44,44]
assert list(a.gained)==[5,12,6] and list(a.lost)==[2,2,8]
s=pd.read_csv(root/'sdm/summary.csv').query("model=='integrated'").set_index(['pool','fd'])
for key,expected in [(('known','sensory'),(15,34,38)),(('known','motor'),(17,39,42)),(('sdm','sensory'),(9,0,38)),(('sdm','motor'),(8,0,42))]:
 assert tuple(s.loc[key,['count','correct','reversals']])==expected,key
for path in (root/'sdm/BatForestSDM.pdf',root/'joint/BatJointSimilarity.pdf'):
 assert path.read_bytes().startswith(b'%PDF')
for line in (root/'inputs.sha256').read_text().splitlines():
 code,path=line.split(maxsplit=1)
 assert hashlib.sha256((root/path).read_bytes()).hexdigest()==code,path
print('Verified joint comparisons, held-out FD summaries, inputs and figures')
