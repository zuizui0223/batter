"""V59A: documented public Ecological Register interface audit; no submission."""
import json,hashlib,re
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin,urlsplit,parse_qs
import requests

OUT=Path("macro_fd_v59a_result.json")
HOME="https://ecoregister.org/"
FORM="https://ecoregister.org/?a=downloadForm"
CAP=3*1024**2
def save(o):
    OUT.write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("V59A_STAGE",o["status"],flush=True)
def public_url(u):
    p=urlsplit(u)
    return p.scheme=="https" and p.hostname in {"ecoregister.org","www.ecoregister.org"} and not p.username and not p.password
def fetch(s,url,r):
    assert public_url(url)
    with s.get(url,stream=True,timeout=(15,40)) as res:
        r.update(http=res.status_code,content_type=res.headers.get("Content-Type",""))
        res.raise_for_status()
        assert public_url(res.url),"redirect outside documented source"
        b=bytearray()
        for c in res.iter_content(65536):
            b.extend(c);assert len(b)<=CAP,"HTML size cap"
    r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    return bytes(b).decode(res.encoding or "utf-8",errors="replace"),res.url
class Parse(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.forms=[];self.links=[];self.f=None;self.sel=None;self.opt=None;self.a=None
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if tag=="form":
            self.f={"action":a.get("action",""),"method":a.get("method","get").lower(),"fields":[]};self.forms.append(self.f)
        if self.f is not None:
            if tag=="input":
                t=a.get("type","text").lower()
                r={"tag":"input","name":a.get("name",""),"type":t,"disabled":"disabled" in a,"required":"required" in a}
                if t in {"radio","checkbox","submit","button"}:r.update(value=a.get("value",""),checked="checked" in a)
                self.f["fields"].append(r)
            elif tag=="select":
                self.sel={"tag":"select","name":a.get("name",""),"multiple":"multiple" in a,"disabled":"disabled" in a,"required":"required" in a,"options":[]};self.f["fields"].append(self.sel)
            elif tag=="option" and self.sel is not None:
                self.opt={"value":a.get("value"),"label":"","selected":"selected" in a,"disabled":"disabled" in a};self.sel["options"].append(self.opt)
            elif tag in {"button","textarea"}:
                self.f["fields"].append({"tag":tag,"name":a.get("name",""),"type":a.get("type",""),"disabled":"disabled" in a})
        if tag=="a":
            self.a={"href":a.get("href",""),"label":""};self.links.append(self.a)
    def handle_data(self,data):
        if self.opt is not None:self.opt["label"]+=data
        if self.a is not None:self.a["label"]+=data
    def handle_endtag(self,tag):
        if tag=="option":self.opt=None
        elif tag=="select":self.sel=None;self.opt=None
        elif tag=="form":self.f=None;self.sel=None;self.opt=None
        elif tag=="a":self.a=None
def clean_link(x,base):
    u=urljoin(base,x["href"]);p=urlsplit(u)
    # Do not export credentials or arbitrary query strings.
    if not public_url(u):return None
    q=parse_qs(p.query)
    if set(q)-{"a","life_forms","taxon","format","type"}:return None
    label=" ".join(x["label"].split())[:150]
    if not (re.search(r"\b(bats?|download)\b",label,re.I) or q.get("a")==["downloadForm"]):return None
    return {"url":u,"label":label}
def audit(html,url):
    p=Parse();p.feed(html)
    links=[v for x in p.links if (v:=clean_link(x,url)) is not None]
    fs=[]
    for f in p.forms:
        u=urljoin(url,f["action"])
        if not public_url(u):continue
        # Hidden/default text field values are never exported.
        q=parse_qs(urlsplit(u).query)
        if set(q)-{"a","life_forms","taxon","format","type"}:continue
        for a in f["fields"]:
            if a["tag"]=="select":
                for x in a["options"]:
                    x["label"]=" ".join(x["label"].split())[:150]
                    if x["value"] is None:x["value"]=x["label"]
            if re.search("password|token|secret|auth|email|login|user",a.get("name",""),re.I):
                a.pop("value",None);a.pop("options",None);a["sensitive_or_login_field"]=True
        f["action"]=u
        f["bat_choice_fields"]=[{"name":a["name"],"choices":[x for x in a.get("options",[]) if re.fullmatch(r"bats?|chiroptera",str(x["value"]),re.I) or re.fullmatch(r"bats?|chiroptera",x["label"],re.I)]} for a in f["fields"] if a.get("tag")=="select"]
        f["bat_choice_fields"]=[x for x in f["bat_choice_fields"] if x["choices"]]
        f["login_or_sensitive_fields"]=any(a.get("sensitive_or_login_field") or a.get("type")=="password" for a in f["fields"])
        fs.append(f)
    return {"relevant_links":links,"forms":fs}
def main():
    o={"status":"START","contract":"e73cfaefd4247c23022e832e2bd3916c4715d180","scope":"official public interface inspection; no data form submission","sources":{}}
    save(o)
    with requests.Session() as s:
        s.headers["User-Agent"]="batter-V59A-public-source-audit/1.0"
        for k,u in [("homepage",HOME),("download_form",FORM)]:
            r={"url":u,"status":"START"};o["sources"][k]=r
            try:
                h,base=fetch(s,u,r);r["interface"]=audit(h,base);r["status"]="COMPLETE"
            except Exception as e:
                r["status"]="SOURCE_STOP";r["error_type"]=type(e).__name__
                if isinstance(e,AssertionError):r["reason"]=str(e)[:150]
            save(o)
    o["status"]="INTERFACE_COMPLETE" if o["sources"]["download_form"]["status"]=="COMPLETE" else "INTERFACE_STOP"
    save(o)
if __name__=="__main__":main()
