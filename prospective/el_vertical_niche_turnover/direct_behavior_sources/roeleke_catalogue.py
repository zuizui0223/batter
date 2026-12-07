import requests,json,hashlib,re
from pathlib import Path
from urllib.parse import urljoin,urlparse
out=Path("roeleke_public_catalogue");out.mkdir(exist_ok=True)
root="https://repository.zalf.de/"
receipt=[]
def get(url,limit):
    try:
        with requests.get(url,timeout=(10,30),stream=True,headers={"User-Agent":"Public scientific data reproducibility audit"}) as r:
            a={"url":url,"final":r.url,"http":r.status_code,"content_type":r.headers.get("content-type","")}
            if r.status_code!=200:return None,a
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>limit:raise ValueError("source exceeds size limit")
            a.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            return bytes(b),a
    except Exception as e:return None,{"url":url,"error":str(e)}
def catalogue(path,label):
    b,a=get(urljoin(root,path),5000000);receipt.append(a)
    if b is None:return {}
    try:
        d=json.loads(b);(out/(label+".json")).write_bytes(b)
        return d
    except Exception:
        a["not_json"]=True
        return {}
def resources(x):
    if isinstance(x,list):
        for y in x:yield from resources(y)
    if isinstance(x,dict):
        if ("pk" in x or "id" in x) and ("resource_type" in x or "title" in x):
            yield x
        for k,v in x.items():
            if k in ("resource","resources","map","maps","dataset","datasets","document","documents","layers","results","linked_resources"):
                yield from resources(v)
def links(x):
    if isinstance(x,list):
        for y in x:yield from links(y)
    elif isinstance(x,dict):
        for k,v in x.items():
            if isinstance(v,str) and (k in ("download_url","url","href") and (k=="download_url" or re.search(r"\.(csv|zip|xlsx|rds|txt)(\?|$)",v,re.I))):
                yield v
            if isinstance(v,(dict,list)):yield from links(v)
d=catalogue("api/v2/resources/916/","map_resource")
m=catalogue("api/v2/maps/916/","map")
# Only exact resource identifiers explicitly linked in the public map metadata.
rs=list(resources(d))+list(resources(m)); ids=set()
for x in rs:
    i=x.get("pk",x.get("id"));t=x.get("resource_type")
    if isinstance(i,int) and i!=916 and t in ("dataset","document","layer"):ids.add(i)
for i in sorted(ids)[:10]:
    dd=catalogue(f"api/v2/resources/{i}/","resource_"+str(i))
    rs.extend(list(resources(dd)))
# For map metadata, also inspect explicit public downloadable links, not inferred GeoServer endpoints.
urls=set(links(d))|set(links(m))
for x in rs:
    perms=x.get("perms")
    if perms is not None and isinstance(perms,list) and "download_resourcebase" not in perms:
        continue
    urls.update(links(x))
for i,u in enumerate(sorted(urls)[:12]):
    u=urljoin(root,u)
    if urlparse(u).scheme!="https":continue
    b,a=get(u,25000000);receipt.append(a)
    if b is not None and not any(k in a.get("content_type","").lower() for k in ["html","json","xml"]):
        name=Path(urlparse(a["final"]).path).name or "download"
        (out/(str(i)+"_"+name)).write_bytes(b)
        a["saved"]=str(i)+"_"+name
(out/"receipt.json").write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt))
