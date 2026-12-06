"""B58L: exact arithmetic decomposition of stored B58K contrasts, no refit."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(x,m):
    if not bool(x):raise ValueError(m)
def close(x,y,m):require(np.allclose(x,y,rtol=1e-10,atol=1e-12),m)
raw=(ROOT/"b58k.zip").read_bytes();require(hashlib.sha256(raw).hexdigest()=="57a8d9eae9c92128673e809e547aff57b7582dd61bc1ffcfe0d551d245f4890d","source pin")
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    require(z.testzip() is None,"CRC")
    def get(n):
        h=[x for x in z.namelist() if x.endswith(n)];require(len(h)==1,n+" unique")
        return z.read(h[0])
    result=json.loads(get("result.json"))
    def frame(n):return pd.read_csv(io.BytesIO(get(n)),keep_default_na=False)
    D=frame("Frugivory_primary_contrasts.csv")
    A=frame("Frugivory_raw_height_contrasts.csv")
    V=frame("Frugivory_primary_reference_held.csv")
    U=frame("Frugivory_raw_height_reference_held.csv")
keys=[k for k in D.columns if k!="contrast_z"]
require(list(D.columns)==list(A.columns) and D[keys].equals(A[keys]),"same observed pair roster")
keys=[k for k in V.columns if k not in ["observed","predicted","gain"]]
require(list(V.columns)==list(U.columns) and V[keys].equals(U[keys]),"same held reference roster/weights")
require(len(D)==186 and len(V)==107,"original rows")
def mean(w,x):return float(w@x)
w=np.zeros(len(D))
for ref,dd in D.groupby("ref"):
    for site,q in dd.groupby("network"):w[q.index]=1/(D.ref.nunique()*dd.network.nunique()*len(q))
close(w.sum(),1,"local weights")
f=A.contrast_z.to_numpy()-D.contrast_z.to_numpy();r=D.contrast_z.to_numpy();t=A.contrast_z.to_numpy()
local={"raw":mean(w,t*t),"family":mean(w,f*f),"within":mean(w,r*r),"cross":mean(w,2*f*r)}
close(local["raw"],local["family"]+local["within"]+local["cross"],"local decomposition")
close(local["raw"],result["arms"]["Frugivory"]["raw_height"]["endpoints"]["local"]["statistic"],"local raw replay")
close(local["within"],result["arms"]["Frugivory"]["primary"]["endpoints"]["local"]["statistic"],"local within replay")
D["raw_contrast"]=t;D["family_contrast"]=f;D["within_family_contrast"]=r;D["weight"]=w
D.to_csv(OUT/"site_contrast_decomposition.csv",index=False)
w=V.weight.to_numpy();close(w.sum(),1,"held weights")
t0=U.observed.to_numpy();p0=U.predicted.to_numpy();tr=V.observed.to_numpy();pr=V.predicted.to_numpy()
tf=t0-tr;pf=p0-pr
def score(t,p,w):
    return {"baseline_mse":mean(w,t*t),"prediction_mse":mean(w,(t-p)**2),
        "gain":mean(w,t*t-(t-p)**2),"sign_agreement":mean(w,(t*p)>0)}
held={"raw":score(t0,p0,w),"family":score(tf,pf,w),"within":score(tr,pr,w),
      "cross_gain":mean(w,2*(tf*tr-(tf-pf)*(tr-pr)))}
close(held["raw"]["gain"],held["family"]["gain"]+held["within"]["gain"]+held["cross_gain"],"held gain closure")
for k,a in [("raw","raw_height"),("within","primary")]:
    for m in ["baseline_mse","gain"]:close(held[k][m],result["arms"]["Frugivory"][a]["endpoints"]["reference"][m],"held replay "+k+m)
V["target_family"]=tf;V["predicted_family"]=pf;V["family_gain"]=tf**2-(tf-pf)**2
V["raw_gain"]=U.gain;V["cross_gain"]=2*(tf*tr-(tf-pf)*(tr-pr))
close(V.raw_gain,V.family_gain+V.gain+V.cross_gain,"row gain closure")
V.to_csv(OUT/"held_reference_gain_decomposition.csv",index=False)
out={"stage":"B58L descriptive arithmetic only","local":local,"held":held,"pair_sites":len(D),
     "held_pair_reference_rows":len(V),"held_pairs":V.pair.nunique(),"held_references":V.held.nunique(),
     "limits":"Site-specific plant family mean component; cross terms retained, no causal or independent variance claim."}
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("B58L_RESULT",json.dumps(out),flush=True)
