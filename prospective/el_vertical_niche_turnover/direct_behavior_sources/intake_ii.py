import requests, json, hashlib, re, concurrent.futures
from urllib.parse import urljoin
from pathlib import Path
from html.parser import HTMLParser
out=Path("behavior_intake_ii");out.mkdir(exist_ok=True)
def get(url,maxbytes=20000000):
    with requests.get(url,headers={"User-Agent":"Research reproducibility source intake","Accept":"*/*"},timeout=(12,25),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>maxbytes: raise ValueError("size limit")
        return bytes(b),r.url,r.headers.get("Content-Type","")
def save(b,name):
    p=out/Path(name).name;p.write_bytes(b)
    return {"name":p.name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest()}
def figshare():
    raw,_,_=get("https://api.figshare.com/v2/articles/31112509",2000000)
    d=json.loads(raw);save(raw,"nagy_metadata.json")
    rows=[]
    for f in d["files"]:
        a={k:f.get(k) for k in ["name","id","size","computed_md5","supplied_md5","download_url"]}
        try:
            if not 0<f["size"]<=2000000: raise ValueError("size limit")
            b,_,_=get(f["download_url"],2000000)
            assert len(b)==f["size"] and hashlib.md5(b).hexdigest()==(f.get("computed_md5") or f.get("supplied_md5"))
            a.update(save(b,"nagy_"+str(f["id"])+"_"+f["name"]));a["status"]="RECOVERED"
        except Exception as e:a.update(status="STOP",error=str(e))
        rows.append(a)
    return rows
def zenodo():
    raw,_,_=get("https://zenodo.org/api/records/4036279",3000000);save(raw,"barre2021_metadata.json")
    rows=[]
    for f in json.loads(raw)["files"]:
        a={k:f.get(k) for k in ["key","size","checksum"]}
        try:
            if not 0<f["size"]<=15000000:raise ValueError("size limit")
            b,_,_=get(f["links"]["self"],15000000)
            assert len(b)==f["size"] and f["checksum"]=="md5:"+hashlib.md5(b).hexdigest()
            a.update(save(b,"barre2021_"+f["key"]));a["status"]="RECOVERED"
        except Exception as e:a.update(status="STOP",error=str(e))
        rows.append(a)
    return rows
class Links(HTMLParser):
    def __init__(self):super().__init__();self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag in ("a","link"):
            d=dict(attrs)
            if d.get("href"):self.links.append(d)
def roeleke():
    res={}
    for name,url in [("datacite","https://api.datacite.org/dois/10.4228/ZALF.DK.112"),("doi","https://doi.org/10.4228/ZALF.DK.112")]:
        try:
            b,final,ct=get(url,4000000);res[name]={"url":final,"content_type":ct,**save(b,"roeleke_"+name+(".json" if "json" in ct else ".html"))}
            if "json" in ct:
                a=json.loads(b)["data"]["attributes"];res[name]["contentUrl"]=a.get("contentUrl");res[name]["title"]=a.get("titles")
                urls=[x for x in (a.get("contentUrl") or []) if isinstance(x,str) and x.startswith("https://")]
            else:
                p=Links();p.feed(b.decode("utf-8",errors="replace"));res[name]["links"]=list(dict.fromkeys(urljoin(final,q["href"]) for q in p.links))
                urls=[u for u in res[name]["links"] if re.search(r"\.(csv|zip|xlsx|rds|txt)(\?|$)",u,re.I)]
            for i,u in enumerate(list(dict.fromkeys(urls))[:10]):
                try:
                    data,fu,ct=get(u,15000000)
                    if "text/html" in ct:raise ValueError("HTML not raw file")
                    res[name].setdefault("downloads",[]).append({"url":fu,"type":ct,**save(data,"roeleke_"+str(i)+"_"+u.split("?")[0].split("/")[-1])})
                except Exception as e:res[name].setdefault("errors",[]).append({"url":u,"error":str(e)})
        except Exception as e:res[name]={"error":str(e)}
    # Official public Movebank API, only anonymous requests. Stop on auth, licence, or non-file response.
    try:
        b,fu,ct=get("https://www.movebank.org/movebank/service/direct-read?entity_type=study&id=622521340",2000000)
        res["movebank_study"]={"type":ct,**save(b,"roeleke_study.txt")}
        # Only a catalogue check here. Do not automatically accept licence terms.
    except Exception as e:res["movebank_study"]={"error":str(e)}
    return res
def one(f):
    try:return {"status":"COMPLETE_INTAKE","result":f()}
    except Exception as e:return {"status":"STOP","error":str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
    fs={k:ex.submit(one,f) for k,f in [("nagy",figshare),("barre2021",zenodo),("roeleke",roeleke)]}
    receipt={k:v.result() for k,v in fs.items()}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False))
print(json.dumps({k:{"status":v["status"],"error":v.get("error")} for k,v in receipt.items()}))
