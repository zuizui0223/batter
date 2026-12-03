"""V95A public catalog inventory only; no data downloads or credentials."""
import json,re
from urllib.parse import urlsplit
from pathlib import Path
import requests
OUT=Path("v95a_catalog");OUT.mkdir(exist_ok=True)
report={"status":"START","collection":"C3043630107-ORNL_CLOUD","scope":"metadata inventory only; no ecological outcome"}
def save():
    (OUT/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
try:
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":report["collection"],"page_size":2000},timeout=(20,90));r.raise_for_status()
    entries=r.json()["feed"]["entry"];report["returned"]=len(entries);report["cmr_hits"]=r.headers.get("CMR-Hits")
    assert len(set(e["id"] for e in entries))==len(entries)
    if report["cmr_hits"] is not None:assert int(report["cmr_hits"])==len(entries)
    inventory=[]
    for e in entries:
        title=e.get("title","");producer=e.get("producer_granule_id","")
        links=sorted(set(urlsplit(x["href"]).path.rsplit("/",1)[-1] for x in e.get("links",[]) if x.get("href","").startswith("https://") and "/data#" in x.get("rel","") and not x.get("inherited")))
        inventory.append({"granule":e["id"],"title":title,"producer_id":producer,"data_basenames":links,"catalog_size_MB":e.get("granule_size")})
    (OUT/"inventory.json").write_text(json.dumps(inventory,indent=2)+"\n")
    p=[x for x in inventory if "pavd" in json.dumps(x).casefold()]
    f=[x for x in p if any("20190417_20230316_12000m" in str(v) for v in [x["title"],x["producer_id"],*x["data_basenames"]])]
    report.update(pavd_records=len(p),full_mission_12km_pavd=f,status="CATALOG_COMPLETE_NO_DOWNLOAD")
except Exception as e:
    report.update(status="STOP",error_type=type(e).__name__)
    if isinstance(e,requests.HTTPError):report["http_status"]=e.response.status_code
    save();raise
save()
