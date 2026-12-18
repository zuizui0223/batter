from pathlib import Path
import base64,hashlib,io,sys,numpy as np
f=Path(sys.argv[1])
assert hashlib.sha256(f.read_bytes()).hexdigest()=='0081a5948191e33b3f9914f4dbe2934d1affa76861962bf3a4d459abc88830e1'
d=np.load(f)
i,j=np.triu_indices(len(d['names']),1)
a=d['ages_ma']
v,code=np.unique(a[:,i,j],return_inverse=True)
assert len(v)<65535 and (a==a.transpose(0,2,1)).all() and not a[:,i,i].any()
buf=io.BytesIO()
np.savez_compressed(buf,names=d['names'],v=v,code=code.astype('uint16').reshape(len(a),-1),draws=d['draw_indices'])
Path(__file__).with_name('tree.b64').write_bytes(base64.encodebytes(buf.getvalue()))
