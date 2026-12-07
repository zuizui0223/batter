import requests,json,hashlib
from pathlib import Path
out=Path("mammaldiet_source");out.mkdir(exist_ok=True)
url="https://zenodo.org/records/4920728/files/MammalDIET_v1.0.txt?download=1"
report={"url":url,"published_md5":"d1eed6fdb254186f81981b2b161285a9"}
try:
    r=requests.get(url,timeout=(10,40));report["http"]=r.status_code;r.raise_for_status()
    b=r.content;assert len(b)<2000000
    md5=hashlib.md5(b).hexdigest();assert md5==report["published_md5"],md5
    (out/"MammalDIET_v1.0.txt").write_bytes(b)
    report.update(status="RECOVERED",bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=md5,header=b.splitlines()[0].decode("latin1"))
except Exception as e:report.update(status="STOP",error=repr(e))
(out/"receipt.json").write_text(json.dumps(report,indent=2))
print(json.dumps(report))
