"""Optional rebuild from archived source and the preceding synthesis."""
import pandas as pd,numpy as np,hashlib,sys
from pathlib import Path
src,panels=sys.argv[1:3]
assert hashlib.sha256(Path(src).read_bytes()).hexdigest()=='0081a5948191e33b3f9914f4dbe2934d1affa76861962bf3a4d459abc88830e1'
z=np.load(src)
names=sorted(set('|'.join(pd.read_csv(panels).query('included and trait=="Digits"').species).split('|'))&set(z['names']))
i=pd.Index(z['names']).get_indexer(names)
assert len(i)==42
np.savez_compressed('ages42.npz',names=names,ages=z['ages_ma'][:,i][:,:,i],draws=z['draw_indices'],height=z['ages_ma'].max((1,2)))
