"""FG2 geographic restriction; replay only frozen FG1 scoring on new subsets."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(v,m):
    if not bool(v): raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
raw=(ROOT/"fg1.zip").read_bytes()
req(sha(raw)=="c3e8975deea6b4cf3ad35c560dc445a5df016605a358e823137e677b81c4f884","FG1 artifact digest")
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    req(z.testzip() is None,"FG1 CRC")
    def member(name):
        k=[p for p in z.namelist() if p==name or p.endswith("/"+name)];req(len(k)==1,name);return z.read(k[0])
    source_support=json.loads(member("support.json"));Y=pd.read_csv(io.BytesIO(member("species_area_mapped_fraction.csv")),index_col=0)
    Z=pd.read_csv(io.BytesIO(member("area_predictors.csv")),index_col=0,dtype={"level2":str})
ar=Y.index.astype(str).tolist();Z=Z.loc[ar];groups=Z.level2.to_numpy(str)
C=source_support["canopy"];U=source_support["understory"];allsp=C+U
def genus(s):return source_support["genus"][s]
def support(s):return len(s)>=3 and len(set(map(genus,s)))>=2
# Same frozen base fields and five height definitions, all already computed by FG1.
axes=["rel_half","rel_third","rel_twothirds","abs10","abs20"]
BASE=[k for k in Z.columns if k not in axes+["level2","parent_n"]]
req(len(BASE)==13 and len(ar)==63 and len(allsp)==10,"saved cohort")
req(Y.columns.tolist()==allsp and Y.index.is_unique and np.isfinite(Y.to_numpy()).all(),"mapped matrix")
req(np.isfinite(Z[BASE+axes].to_numpy()).all(),"predictor matrix")
p=Path(__file__).with_name("fg1_fruit_guild_macro.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="5756e1db88d85abf1f30992519965bbe51d26f5a","FG1 code pin")
prefix,sep,rest=raw.decode().partition("\ndef partial(");req(sep,"scoring start")
body,sep,_=rest.partition("\nmask=np.ones");req(sep,"scoring stop")
exec(compile("def partial("+body,str(p),"exec"),globals())
masks={"core_79_84":np.isin(groups,[str(i) for i in range(79,85)]),"broad_79_85":np.isin(groups,[str(i) for i in range(79,86)])}
out={}
for label,mask in masks.items():
    ledger={"areas":np.array(ar)[mask].tolist(),"groups":sorted(set(groups[mask])),"parents":int(Z.loc[np.array(ar)[mask],"parent_n"].sum())}
    arms={a:score(label+"_"+a,C,U,a,mask) for a in axes}
    for g in sorted(set(map(genus,allsp))):arms["omit_genus_"+g]=score(label+"_omit_genus_"+g,[s for s in C if genus(s)!=g],[s for s in U if genus(s)!=g],"rel_half",mask)
    for s in allsp:arms["omit_species_"+s]=score(label+"_omit_species_"+s,[v for v in C if v!=s],[v for v in U if v!=s],"rel_half",mask)
    arms["omit_brazil"]=score(label+"_omit_brazil",C,U,"rel_half",mask&(groups!="84"))
    out[label]={"support":ledger,"arms":arms}
pd.DataFrame(pred).to_csv(OUT/"held_predictions.csv",index=False)
(OUT/"result.json").write_text(dump(out))
print("FG2_RESULT",dump({k:{"support":v["support"],"arms":{a:{b:c for b,c in t.items() if b!="folds"} for a,t in v["arms"].items()}} for k,v in out.items()}),flush=True)
