"""Read back immutable V1 ZIP; audit saved arrays and GeoTIFFs, not a refit."""
import hashlib,io,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from rasterio.io import MemoryFile

raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="56c09a170cea9e766fdd52e320a0dac8586fe928af2bab0480031d8809797e75"
out={}
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    assert z.testzip() is None
    paths={Path(n).name:n for n in z.namelist() if not n.endswith("/")}
    assert len(paths)==len([n for n in z.namelist() if not n.endswith("/")])
    rec=json.loads(z.read(paths["receipt.json"]))
    for name in ["bernard","gregorin"]:
        with np.load(io.BytesIO(z.read(paths[name+"_potential_layer_mass.npz"])),allow_pickle=False) as a:
            H=a["horizontal"];J=a["joint"];M=a["valid_mask"];names=a["species"].tolist();T=a["affine"];crs=str(a["crs"])
        assert H.shape[0]==len(names) and J.shape==(len(names),2,*H.shape[1:])
        assert np.isfinite(J).all() and (J>=0).all()
        assert (J[:,:,~M]==0).all()
        assert np.max(abs(H.sum(axis=(1,2))-1))<1e-12
        assert np.max(abs(J.sum(axis=(1,2,3))-1))<1e-12
        assert np.max(abs(J.sum(1)-H))<1e-12
        with MemoryFile(z.read(paths[name+"_potential_layer_mass.tif"])) as mem, mem.open() as ds:
            assert str(ds.crs)==crs and np.allclose(list(ds.transform)[:6],T)
            assert list(ds.descriptions)==[s+"__"+l for s in names for l in ["lower","upper"]]
            a=ds.read(masked=True)
            assert np.array_equal(np.ma.getmaskarray(a),np.broadcast_to(~M,a.shape))
            ferr=float(np.max(abs(a.filled(0).reshape(J.shape)-J)))
            assert ferr<1e-8
        d=pd.read_csv(io.BytesIO(z.read(paths[name+"_overlap.csv"]))).set_index(["a","b"])
        assert len(d)==len(names)*(len(names)-1)//2
        maxerr=0.
        for i,j in itertools.combinations(range(len(names)),2):
            v=d.loc[names[i],names[j]]
            x=float(np.minimum(H[i],H[j]).sum());y=float(np.minimum(J[i],J[j]).sum())
            assert y<=x+1e-12
            maxerr=max(maxerr,abs(x-v.O2),abs(y-v.O3),abs(x-y-v.delta))
        assert maxerr<1e-12
        out[name]={"species":len(names),"cells":int(M.sum()),"pairs":len(d),"max_pair_replay_error":maxerr,"max_float32_raster_error":ferr}
print("LAYERED_AUDIT="+json.dumps(out,separators=(",",":")),flush=True)
