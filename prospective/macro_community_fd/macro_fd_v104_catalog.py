"""V104 exact original mapped metadata catalog, no geometry or outcomes."""
import hashlib,io,json,re
from pathlib import Path
import pandas as pd,requests
out=Path("v104_catalog");out.mkdir(exist_ok=True)
r={"status":"START","protocol":"c5e9e24753a8666c75bbafe36e94097f8390d538","scope":"archived MDD v1.2 published catalog; no actual forest or spatial eligibility"}
def save():(out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
try:
 u="https://zenodo.org/records/6644198/files/mdd_spList_wFamilieswOrders_mapped_6362species.csv?download=1"
 q=requests.get(u,timeout=(15,60));q.raise_for_status();b=q.content
 assert len(b)==579854 and hashlib.md5(b).hexdigest()=="4a800c367f7f8d767779d2f68df40f93" and hashlib.sha256(b).hexdigest()=="af5ec5a53f9f1c241bc06d1dc5e2b4521627589bddd9ee7dd17bec301597ff84"
 d=pd.read_csv(io.BytesIO(b),keep_default_na=False);assert len(d)==6362 and list(d)==["Order","Family","Genus","Species","MDD_SciName","Digitisable","diffSinceCMW","CMW_SciName","shp_orig"]
 a=d[d.Order.str.casefold().str.strip()=="chiroptera"].copy();a["normalized"]=a.MDD_SciName.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
 assert a.normalized.str.fullmatch(r"[a-z-]+_[a-z-]+").all() and a.normalized.is_unique and a.Family.ne("").all() and a.Genus.ne("").all()
 # Preserve original labels rather than guessing map-availability semantics.
 a.to_csv(out/"chiroptera_catalog.csv",index=False)
 r.update(status="CATALOG_COMPLETE",bytes=len(b),metadata_sha256=hashlib.sha256(b).hexdigest(),rows=len(d),bat_taxa=len(a),families=int(a.Family.nunique()),genera=int(a.Genus.nunique()),digitisable=a.Digitisable.astype(str).value_counts().to_dict(),shp_orig=a.shp_orig.astype(str).value_counts().to_dict(),cross_tab=pd.crosstab(a.Digitisable.astype(str),a.shp_orig.astype(str)).to_dict())
except requests.HTTPError as e:
 r.update(status="SOURCE_STOP",http_status=e.response.status_code);save();raise SystemExit(1)
except Exception as e:
 r.update(status="STOP",error_type=type(e).__name__);save();raise
save()
