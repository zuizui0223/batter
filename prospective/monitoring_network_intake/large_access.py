"""Two pinned public Access files; exact length and bounded intake."""
import json,hashlib,subprocess,collections
from pathlib import Path
import intake as v
v.OUT=Path("large_access_results");v.OUT.mkdir(exist_ok=True)
v.R={"status":"START","design":"8c2ace622d1781db631d93d8f09d88814b6317e9","sources":{},"limits":["Schema and support only; do not infer operation from deployment dates or missing detections.","No raw records or identifiers exported."]}
SPECS=[("midn_virginia_2019","https://irma.nps.gov/DataStore/DownloadFile/636745?Reference=2271992",908894208),("glen_canyon_2019","https://irma.nps.gov/DataStore/DownloadFile/629924?Reference=2266883",670855168)]
v.TOTAL=sum(x[2] for x in SPECS)
def main():
    v.save()
    for name,url,n in SPECS:
        e=v.R["sources"][name]={"url":url,"expected_bytes":n,"status":"START"}
        p=v.TMP/(name+".accdb")
        v.R["status"]="DOWNLOAD_"+name;v.save()
        try:
            with v.S.get(url,stream=True,timeout=(15,90)) as q:
                e.update(http=q.status_code,declared_bytes=q.headers.get("Content-Length"))
                v.save();q.raise_for_status()
                v.need(int(q.headers.get("Content-Length",0))==n,"exact declared length")
                h=hashlib.sha256();count=0
                with p.open("wb") as f:
                    for b in q.iter_content(4*1024**2):
                        count+=len(b);v.used+=len(b)
                        v.need(count<=n and v.used<=v.TOTAL,"byte cap")
                        h.update(b);f.write(b)
                v.need(count==n,"exact received bytes")
                e.update(bytes=count,sha256=h.hexdigest())
            with p.open("rb") as f:magic=f.read(64)
            v.need(b"Standard ACE DB" in magic or b"Standard Jet DB" in magic,"Access signature")
            e["status"]="SCHEMA_AUDIT";v.R["status"]="PROFILE_"+name;v.save()
            e["profile"]=v.mdb_profile(p)
            e["status"]="PROFILED"
        except Exception as ex:
            e.update(status="SOURCE_STOP",error_type=type(ex).__name__)
        finally:
            p.unlink(missing_ok=True);v.save()
    v.R["total_downloaded_bytes"]=v.used
    v.R["status"]="COMPLETE_SCHEMA_ONLY";v.save()
if __name__=="__main__":main()
