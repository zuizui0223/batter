import requests,pathlib,hashlib,json
u="https://zenodo.org/api/records/12659505"; S=requests.Session(); S.headers["Accept-Encoding"]="identity"
r=S.get(u,timeout=(10,30));r.raise_for_status();m=r.json()
name="Table A4.1 - TuneuCorral et al. 2024.xlsx"; md5="eff5d9a363094da6ca54e0fa03a8644c"
f=next(x for x in m["files"] if x["key"]==name);assert f["checksum"]=="md5:"+md5
r=S.get(f["links"]["self"],timeout=(10,30));r.raise_for_status();b=r.content;assert len(b)==f["size"] and hashlib.md5(b).hexdigest()==md5
out=pathlib.Path("fd13_counts");out.mkdir(exist_ok=True);(out/name).write_bytes(b);(out/"receipt.json").write_text(json.dumps({"record":12659505,"file":name,"bytes":len(b),"md5":md5,"sha256":hashlib.sha256(b).hexdigest()},indent=2))
