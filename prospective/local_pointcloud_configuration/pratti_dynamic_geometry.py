"""Read measured wing geometry, not anatomical wingspan or MND."""
import io,json,hashlib,zipfile
from pathlib import Path
import numpy as np
from scipy.spatial.distance import pdist
from openpyxl import load_workbook
out=Path("direct_flight_accession_output")
archive=out/"Rahman.zip"
with zipfile.ZipFile(archive) as z:
    p=[x for x in z.namelist() if x.endswith("Raw_data_for_an_ascending_right_turn_of_Hipposiderous_Pratti.xlsx")]
    assert len(p)==1
    raw=z.read(p[0])
assert hashlib.sha256(raw).hexdigest()=="3e79e165e227aebd8bb976fc8209ced93b30f4b140798485b16bd205e339fc5f"
w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
desc=list(w["Description"].values)
arr=np.stack([np.array(list(w[k].values),dtype=float) for k in ["x_coord","y_coord","z_coord"]],axis=-1)
w.close()
assert arr.shape==(55,114,3) and np.isfinite(arr).all()
d=np.array([pdist(q).max() for q in arr])
r=np.array([np.sqrt(np.max(np.sum((q[:,None,:]-q[None,:,:])**2,axis=-1))) for q in arr])
np.testing.assert_allclose(d,r,atol=1e-12,rtol=1e-12)
theta=.61
Q=np.array([[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1]])
np.testing.assert_allclose(d,[pdist(q@Q.T+[1.2,-.7,2.]).max() for q in arr],atol=1e-12,rtol=1e-12)
res={"status":"PASS","n_frames":55,"n_points_per_frame":114,"n_individuals":1,"description":desc,"min":float(d.min()),"median":float(np.median(d)),"max":float(d.max()),"min_over_max":float(d.min()/d.max()),"range_relative_to_max":float((d.max()-d.min())/d.max()),"frame_of_min_1based":int(d.argmin()+1),"frame_of_max_1based":int(d.argmax()+1),"frames":[{"frame_1based":i+1,"max_point_separation":float(x)} for i,x in enumerate(d)],"scope":"observed/reconstructed surface point-set diameter, not wingspan, not MND, not statistical replication; not the CT individual"}
(out/"pratti_geometry.json").write_text(json.dumps(res,indent=2)+"\n")
print("PRATTI_GEOMETRY "+json.dumps(res),flush=True)
