import requests,hashlib,json,pathlib,io,re,gzip,base64
import pandas as pd
import numpy as np
import rdata
O=pathlib.Path("lad_extract");O.mkdir(exist_ok=True)
manifest={
"LAD_PROFILE_n3_p097_nperc500_ALL.Rdata":"fa62d0cd1ac5b8fa19af6134e99821a5cb5c77cf127d67d91609ac5a039ff104",
"dados_field_gLiDAR_byTransecto.csv":"291c4f99cb22f2e61c554c2c437e70dbd3f3dc545f05fc9fdab9e5c8906e0046",
"8 O SCRIPT_analysis to paper.R":"7d9101094a5aa6785912ec745e3d812e514c301a12ae5f7c7b92e11198ea0606",
"LiDAR_metrics_field_plots.csv":"1362fa7e16b95d4d035315cf525f7c5fca589527d7e41296ab67688dbea75368",
"dados_plot_field_ALSLiDAR.csv":"3bb194dac61457913959cd220fe505729ec0fc53212ee2975895ab77f21aea4a"}
from urllib.parse import quote
for n,h in manifest.items():
 r=requests.get("https://zenodo.org/api/records/3241782/files/"+quote(n,safe="")+"/content",timeout=35);r.raise_for_status();b=r.content
 assert hashlib.sha256(b).hexdigest()==h,(n,hashlib.sha256(b).hexdigest());(O/n).write_bytes(b)
script=(O/"8 O SCRIPT_analysis to paper.R").read_bytes().decode("latin1").splitlines()
ix=set()
for i,l in enumerate(script):
 if re.search(r"LAD_PROFILE|LAD.profile|LAD_profile|dados_field_gLiDAR|LiDAR_metrics_field_plots|dados_plot_field_ALSLiDAR",l,re.I):
  ix.update(range(max(0,i-4),min(len(script),i+7)))
print("AUTHOR_CODE="+json.dumps([[i+1,script[i]] for i in sorted(ix)],ensure_ascii=True),flush=True)
obj=rdata.read_rda(O/"LAD_PROFILE_n3_p097_nperc500_ALL.Rdata")
def convert(x):
 if isinstance(x,pd.DataFrame):return {"type":"dataframe","shape":list(x.shape),"columns":list(map(str,x.columns)),"index":list(map(str,x.index)),"data":x.astype(object).where(pd.notna(x),None).values.tolist()}
 if isinstance(x,pd.Series):return {"type":"series","index":list(map(str,x.index)),"data":x.astype(object).where(pd.notna(x),None).tolist()}
 if hasattr(x,"dims") and hasattr(x,"values"):return {"type":"array","dims":list(x.dims),"coords":{str(k):np.asarray(v).tolist() for k,v in x.coords.items()},"data":np.asarray(x.values).tolist()}
 if isinstance(x,np.ndarray):return {"type":"array","shape":list(x.shape),"data":x.tolist()}
 if isinstance(x,dict):return {str(k):convert(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [convert(v) for v in x]
 if isinstance(x,np.generic):return x.item()
 return x
g=pd.read_csv(O/"dados_field_gLiDAR_byTransecto.csv")
assert len(g)==35 and g.PLOT.nunique()==18
cols=["transect","local","parcela","posicao","dist.edge","altura_maxima","altura_media","rugosidade","skyshots","gap.frac_10m","gap.frac_15m","LAI","PLOT"]
out={"rdata":convert(obj),"transects":g[cols].to_dict("records"),"source_hashes":manifest}
# The two other CSVs may use nonstandard source delimiters. Read headers for repair only.
for n in ["LiDAR_metrics_field_plots.csv","dados_plot_field_ALSLiDAR.csv"]:
 t=(O/n).read_bytes().decode("latin1").splitlines()
 print("CSV_HEADER="+json.dumps({"name":n,"lines":t[:4]},ensure_ascii=True),flush=True)
raw=json.dumps(out,ensure_ascii=True,default=lambda x:str(x),allow_nan=True)
(O/"lad_extracted.json").write_text(raw)
print("LAD_SCHEMA="+json.dumps({str(k):{"class":str(type(v)),"shape":getattr(v,"shape",None)} for k,v in obj.items()}),flush=True)
print("LAD_DATA_B64="+base64.b64encode(gzip.compress(raw.encode(),mtime=0)).decode(),flush=True)
