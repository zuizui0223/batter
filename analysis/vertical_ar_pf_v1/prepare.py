"""Optional rebuild using the original archived node ages and results/data.csv."""
import numpy as np,pandas as pd,hashlib,sys
from pathlib import Path
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='0081a5948191e33b3f9914f4dbe2934d1affa76861962bf3a4d459abc88830e1'
p=np.load(src)
i=pd.Index(p['names']).get_indexer(sorted(pd.read_csv('results/data.csv').sp.unique()))
assert len(i)==59 and min(i)>=0
np.savez_compressed('ages.npz',names=p['names'][i],ages=p['ages_ma'][:,i][:,:,i],height=p['ages_ma'].max((1,2)),draws=p['draw_indices'])
