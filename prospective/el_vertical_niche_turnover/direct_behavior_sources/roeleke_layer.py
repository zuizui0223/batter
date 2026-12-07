import requests,json,hashlib
from pathlib import Path
from urllib.parse import urljoin
out=Path("roeleke_public_layer");out.mkdir(exist_ok=True)
root="https://repository.zalf.de/"
receipt={}
try:
    u=root+"api/v2/resources/914/"
    r=requests.get(u,timeout=30);r.raise_for_status()
    (out/"metadata.json").write_bytes(r.content)
    d=r.json()["resource"]
    assert str(d["pk"])=="914" and "foraging_strategies_study" in d["title"]
    assert "download_resourcebase" in d["perms"], "no anonymous download permission"
    url=d.get("download_url")
    assert url, "public resource does not expose download URL"
    receipt.update(title=d["title"],pk=d["pk"],perms=d["perms"],download_url=url)
    with requests.get(urljoin(root,url),timeout=(15,60),stream=True) as resp:
        receipt.update(status=resp.status_code,content_type=resp.headers.get("Content-Type"),disposition=resp.headers.get("Content-Disposition"))
        resp.raise_for_status()
        b=bytearray()
        for c in resp.iter_content(65536):
            b.extend(c)
            if len(b)>25000000:raise ValueError("size budget")
        if b[:4]==b"PK\x03\x04":name="layer.zip"
        elif "csv" in resp.headers.get("Content-Type","").lower():name="layer.csv"
        elif "json" in resp.headers.get("Content-Type","").lower():
            data=json.loads(b)
            assert data.get("type")=="FeatureCollection" and len(data.get("features",[]))>0
            assert {"altitude_asl","timestamp","buzz","individual_local_identifier"}.issubset(data["features"][0]["properties"])
            name="layer.geojson"
            receipt.update(feature_count=len(data["features"]))
        else:raise ValueError("unexpected content type or file signature")
        (out/name).write_bytes(b)
        receipt.update(file=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
except Exception as e:receipt["error"]=repr(e)
(out/"receipt.json").write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt))
