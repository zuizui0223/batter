#!/usr/bin/env python3
"""V4A: retrieve behavior source metadata and audit P2023 speed-only support."""
import argparse,csv,io,json,hashlib,re,zipfile
from pathlib import Path
from collections import Counter,defaultdict
from urllib.parse import urljoin
import requests,numpy as np
from bs4 import BeautifulSoup
import v2
v1=v2.v1;pre=v1.pre;wall=v1.wall;need=v1.need
API="https://datarepository.movebank.org/server/api/"
GPS_UUID="82b726a4-bc78-497a-81d9-a19844cb61fc"
DOI="10.5441/001/1.k8n02jn8"
ARTICLE="https://www.frontiersin.org/journals/ecology-and-evolution/articles/10.3389/fevo.2019.00200/full"
def sha(b):return hashlib.sha256(b).hexdigest()
def get_json(u,params=None):
    res=requests.get(u,params=params,headers={"User-Agent":"batter-public-data-audit/1.0","Accept":"application/json"},timeout=40)
    res.raise_for_status();return res.json()
def link(o,k):return o.get("_links",{}).get(k,{}).get("href")
def embedded(o,k):
    a=o.get("_embedded",{}).get(k,[])
    return a if isinstance(a,list) else [a]
def file_record(b):
    return {k:b.get(k) for k in ["uuid","name","sizeBytes","checkSum","sequenceId","bundleName","mimeType"] if k in b}|{"content":link(b,"content")}
def prefix(u,n=4_000_000):
    with requests.get(u,headers={"Range":f"bytes=0-{n-1}","User-Agent":"batter-public-data-audit/1.0"},stream=True,timeout=60) as r:
        r.raise_for_status();buf=bytearray()
        for c in r.iter_content(65536):
            buf.extend(c[:n-len(buf)])
            if len(buf)>=n:break
        return bytes(buf),{"status_code":r.status_code,"content_range":r.headers.get("Content-Range"),"content_length":r.headers.get("Content-Length"),"prefix_bytes":len(buf),"prefix_sha256":sha(buf)}
def bounded(u,n):
    with requests.get(u,stream=True,timeout=90,headers={"User-Agent":"batter-public-data-audit/1.0"}) as r:
        r.raise_for_status()
        if r.headers.get("Content-Length","").isdigit():need(int(r.headers["Content-Length"])<=n,"download budget")
        buf=bytearray()
        for c in r.iter_content(262144):
            buf.extend(c);need(len(buf)<=n,"download budget")
    return bytes(buf)
def table_schema(raw,name):
    import pandas as pd
    if raw[:2]==b"PK" and name.lower().endswith(".xlsx"):
        book=pd.ExcelFile(io.BytesIO(raw));frames=[(s,book.parse(s)) for s in book.sheet_names]
    else:
        # text CSV/TSV only, do not interpret PDF as table
        txt=raw.decode("utf-8-sig")
        dialect=csv.Sniffer().sniff(txt[:8192],delimiters=",\t;")
        frames=[("table",pd.read_csv(io.StringIO(txt),sep=dialect.delimiter,low_memory=False))]
    out=[]
    for sheet,d in frames:
        keys=[str(x) for x in d.columns];candidates=[k for k in keys if re.search(r"(^id$|animal|individual|tag|bat|time|date|lon|lat|event|speed|wing|flap|odba|freq|behav)",k,re.I)]
        out.append({"sheet":sheet,"rows":len(d),"fields":keys,"key_support":{k:{"nonmissing":int(d[k].notna().sum()),"unique":int(d[k].nunique())} for k in candidates}})
    return out
def source_audit(out):
    r={"stage":"SOURCE_SCHEMA_ONLY","doi":DOI,"errors":[],"files":[],"supplements":[]}
    def error(stage,e):r["errors"].append({"stage":stage,"type":type(e).__name__,"detail":str(e)[:250]})
    item=None
    try:
        d=get_json("https://api.datacite.org/dois/"+DOI)["data"]["attributes"]
        r["datacite"]={k:d.get(k) for k in ["url","titles","rightsList","relatedIdentifiers","sizes","formats"]};u=d.get("url","")
        if re.search(r"/items/[0-9a-f-]{36}",u):item=get_json(API+"core/items/"+u.rstrip("/").split("/")[-1])
    except Exception as e:error("datacite",e)
    try:
        b=get_json(API+"core/bitstreams/"+GPS_UUID);r["pinned_gps_metadata"]=file_record(b)
        bun=get_json(link(b,"bundle") or API+"core/bitstreams/"+GPS_UUID+"/bundle")
        if "uuid" not in bun:bun=embedded(bun,"bundles")[0]
        r["bundle"]={k:bun.get(k) for k in ["uuid","name"]}
        iu=link(bun,"item") or API+"core/bundles/"+bun["uuid"]+"/item"
        item=get_json(iu)
        if "uuid" not in item:item=embedded(item,"items")[0]
    except Exception as e:error("bitstream_to_item",e)
    if item is None:
        try:
            d=get_json(API+"discover/search/objects",{"query":'"'+DOI+'"',"size":10})
            r["search_item_hits"]=len(embedded(d.get("_embedded",{}).get("searchResult",{}),"objects"))
            cand=[]
            for x in embedded(d.get("_embedded",{}).get("searchResult",{}),"objects"):
                obj=x.get("_embedded",{}).get("indexableObject",{})
                meta=obj.get("metadata",{})
                if any(DOI in str(v.get("value","")).lower() for a in meta.values() for v in a):cand.append(obj)
            if len(cand)==1:item=cand[0]
        except Exception as e:error("doi_search",e)
    if item:
        try:
            r["item"]={"uuid":item["uuid"],"name":item.get("name"),"metadata":{k:v for k,v in item.get("metadata",{}).items() if re.search("identifier|rights|license|title|date.issued",k)}}
            bundles=get_json(link(item,"bundles") or API+"core/items/"+item["uuid"]+"/bundles",{"size":100})
            for bun in embedded(bundles,"bundles"):
                if bun.get("name") not in ["ORIGINAL","LICENSE"]:continue
                dat=get_json(link(bun,"bitstreams") or API+"core/bundles/"+bun["uuid"]+"/bitstreams",{"size":100})
                for b in embedded(dat,"bitstreams"):
                    f=file_record(b);f["bundle"]=bun.get("name");r["files"].append(f)
            need(any(f.get("uuid")==GPS_UUID for f in r["files"]),"pinned GPS file missing from item")
        except Exception as e:error("inventory",e)
    # Bounded access to actual ACC header and small readme, not full huge file.
    for f in r["files"]:
        name=f.get("name","");u=f.get("content") or API+"core/bitstreams/"+f["uuid"]+"/content"
        if re.search(r"accel|acc[._ -]",name,re.I) and not re.search("readme|description",name,re.I):
            try:
                b,rr=prefix(u);f["prefix"]=rr
                if b[:2]==b"PK":f["prefix"]["format"]="zip; full member inventory not obtained"
                elif b[:2]==b"\x1f\x8b":f["prefix"]["format"]="gzip; no complete decoded rows claimed"
                else:
                    first=b.split(b"\n",1)[0].decode("utf-8-sig",errors="replace")
                    if len(first)<10000:f["prefix"]["header"]=next(csv.reader([first]))
                if int(f.get("sizeBytes") or 0)>0 and int(f["sizeBytes"])<=250_000_000:f["full_source_budget"]="ELIGIBLE_LATER_FULL_READ"
                else:f["full_source_budget"]="STOP_LARGE_OR_UNKNOWN"
            except Exception as e:error("acc_prefix",e)
        elif re.search(r"readme|license",name,re.I) and int(f.get("sizeBytes") or 0)<2_000_000:
            try:
                b=bounded(u,2_000_000);f["downloaded"]={"bytes":len(b),"sha256":sha(b)}
                if name.lower().endswith((".txt",".md")):
                    # source semantics only, redact any location/animal metadata by limiting to field-description lines
                    lines=b.decode("utf8",errors="replace").splitlines()
                    f["schema_lines"]=[x[:400] for x in lines if re.search("acceleration|sampling frequency|axis|scale|timestamp|height|licen[cs]e",x,re.I)][:30]
            except Exception as e:error("readme",e)
    links=set()
    try:
        h=requests.get(ARTICLE,timeout=45);h.raise_for_status()
        soup=BeautifulSoup(h.text,"html.parser")
        for a in soup.find_all("a",href=True):
            u=urljoin(h.url,a["href"]);tx=a.get_text(" ",strip=True)
            if re.search(r"\.(csv|xlsx|tsv|zip|rdata)(\?|$)",u,re.I) and ("00200" in u or re.search("supplement|dataset|data sheet",tx,re.I)):links.add(u)
            if re.search(r"figshare.com/(articles|ndownloader)/",u):links.add(u)
        r["article_candidate_urls"]=sorted(links)[:20]
    except Exception as e:error("article_links",e)
    try:
        search=requests.post("https://api.figshare.com/v2/articles/search",json={"search_for":"Overall Dynamic Body Acceleration in Straw-Colored Fruit Bats Increases in Headwinds but Not With Airspeed","limit":25},timeout=40);search.raise_for_status()
        for a in search.json():
            if "straw-colored fruit bats" not in a.get("title","").lower() or "headwinds" not in a.get("title","").lower():continue
            d=get_json("https://api.figshare.com/v2/articles/"+str(a["id"]))
            r.setdefault("figshare_records",[]).append({"id":d["id"],"title":d.get("title"),"doi":d.get("doi"),"files":[{k:f.get(k) for k in ["name","size","downloadUrl","computed_md5"]} for f in d.get("files",[])]})
            for f in d.get("files",[]):
                if f["size"]<=25_000_000 and re.search(r"\.(csv|xlsx|tsv|zip|rdata)$",f["name"],re.I):links.add(f["downloadUrl"])
    except Exception as e:error("figshare",e)
    try:
        ep=get_json("https://www.ebi.ac.uk/europepmc/webservices/rest/search",{"query":"DOI:10.3389/fevo.2019.00200","format":"json"})
        for a in ep.get("resultList",{}).get("result",[]):
            if a.get("pmcid"):
                u="https://www.ebi.ac.uk/europepmc/webservices/rest/"+a["pmcid"]+"/supplementaryFiles"
                links.add(u);r["pmcid"]=a["pmcid"]
    except Exception as e:error("europepmc",e)
    # Article HTML often exposes the canonical publisher file links in XML/JSON instead of anchors.
    try:
        for u in re.findall(r"https?[^\"'\\s<>]+(?:\\.csv|\\.xlsx|\\.tsv)(?:\\?[^\"'\\s<>]*)?",h.text if 'h' in locals() else "",re.I):
            if "00200" in u:links.add(u.replace("&amp;","&"))
    except Exception as e:error("html_assets",e)
    for i,u in enumerate(sorted(links)[:10]):
        # Skip landing pages, fetch only documented/download links.
        if not (re.search(r"\.(csv|xlsx|tsv|zip|rdata)(\?|$)",u,re.I) or "supplementaryFiles" in u or "ndownloader/files/" in u):continue
        try:
            b=bounded(u,25_000_000);rec={"url":u,"bytes":len(b),"sha256":sha(b)}
            r["supplements"].append(rec)
            name=u.split("?")[0].split("/")[-1]
            if b[:2]==b"PK":
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    ns=z.namelist()
                    if "[Content_Types].xml" in ns:
                        rec["schema"]=table_schema(b,"table.xlsx");(out/f"supplement_{i}.xlsx").write_bytes(b)
                    else:
                        rec["members"]=[{"name":a.filename,"size":a.file_size} for a in z.infolist()]
                        for k,mem in enumerate(z.infolist()):
                            if mem.file_size<=25_000_000 and re.search(r"\.(csv|xlsx|tsv|txt)$",mem.filename,re.I):
                                try:raw=z.read(mem);rec.setdefault("tables",[]).append({"member":mem.filename,"sha256":sha(raw),"schema":table_schema(raw,mem.filename)})
                                except Exception as e:error("supplement_member_schema",e);continue
                                (out/f"supplement_{i}_{k}{Path(mem.filename).suffix}").write_bytes(raw)
            elif b[:4] not in [b"%PDF",b"<!DO",b"<htm"] and not b.startswith(b"<"):
                rec["schema"]=table_schema(b,name);(out/f"supplement_{i}.csv").write_bytes(b)
            else:rec["status"]="NON_TABULAR"
        except Exception as e:error("supplement",e)
    r["status"]="SOURCE_AUDIT_COMPLETE"
    return r
def p2023_audit():
    r={"status":"START","panel":"phyllostomus_2023"}
    panel=r["panel"];s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==panel)
    raw=wall.get(s["url"],180);inv=pre.inventory(raw,s)
    r["source_sha256"]=inv["sha256"];reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""));cols={pre.norm(k):k for k in reader.fieldnames}
    need("ground_speed" in cols,"ground speed field")
    speeds=defaultdict(list)
    for a in reader:
        who=a.get(cols[pre.norm(s["iid"])],"").strip();t=pre.time(a.get(cols[pre.norm(s["time"])],""));sp=pre.number(a.get(cols["ground_speed"]))
        if who and t is not None:speeds[(who,t.timestamp())].append(sp)
    original_get=wall.get
    wall.get=lambda u,timeout=90:raw if u==s["url"] else original_get(u,timeout)
    original_source=v1.source;lookup={}
    def source_capture(p,r0):
        xy,z,ids,t,dt=original_source(p,r0)
        for a,i,tt,dd in zip(xy,ids,t,dt):
            k=(str(i),*a.ravel(),float(dd))
            v=[speeds.get((str(i),float(tt)),[]),speeds.get((str(i),float(tt+dd)),[])]
            # Native millisecond timestamp addition can differ by one float ulp.
            if not v[1]:
                q=round((tt+dd)*1000)/1000;v[1]=speeds.get((str(i),q),[])
            val=tuple(a[0] if len(a)==1 and a[0] is not None else np.nan for a in v)
            lookup.setdefault(k,[]).append(val)
        return xy,z,ids,t,dt
    v1.source=source_capture
    sr={};d,status=v2.prep(panel,sr);need(d is not None,"V2 prep "+status)
    old=json.loads((v1.HERE/"v2_phyllostomus_2023_receipt.json").read_text())
    need(len(d["ids"])==old["eligible_pairs"]==2005 and len(set(d["ids"]))==20 and sr["height_reference_diagnostics"]["exact_counts"]==old["height_reference_diagnostics"]["exact_counts"] and sr["raw_sha256"]==old["raw_sha256"],"V2 replay")
    vals=[];amb=0
    for a,i,dd in zip(d["xy"],d["ids"],d["dt"]):
        z=lookup.get((str(i),*a.ravel(),float(dd)),[])
        if len(z)!=1:amb+=1;vals.append((np.nan,np.nan))
        else:vals.append(z[0])
    sp=np.array(vals);_,_,dist=v2.GEO.inv(d["xy"][:,0,0],d["xy"][:,0,1],d["xy"][:,1,0],d["xy"][:,1,1]);gs=dist/d["dt"];ids=d["ids"];y=d["y"]
    finite=np.isfinite(sp).all(1);okfield=finite&(sp>=0).all(1)&(sp<=15).all(1);okseg=gs<=15
    c=Counter(ids[okfield&okseg]);keep=okfield&okseg&np.isin(ids,[i for i,n in c.items() if n>=10])
    def stat(m):
        if not m.any():return {"rows":0,"individuals":0}
        w=v1.wt(ids[m]);return {"rows":int(m.sum()),"individuals":len(set(ids[m])),"negative_raw":float(np.mean(y[m]<0)),"negative_individual_equal":float(w@(y[m]<0)),"height_quantiles":np.quantile(y[m],[0,.05,.5,.95,1]).tolist(),"speed_quantiles":np.quantile(gs[m],[0,.5,.95,1]).tolist()}
    r.update(raw_ground_speed_field=cols["ground_speed"],ambiguous_or_missing_pair_keys=amb,recorded_speed_missing_pairs=int((~finite).sum()),complete_case_pairs=int(finite.sum()),cohort={"all":stat(np.ones(len(ids),bool)),"segment15":stat(okseg),"recorded15":stat(okfield),"both15":stat(okfield&okseg),"both15_individual_gate":stat(keep),"removed_speed_or_missing":stat(~(okfield&okseg))},source_replay=True)
    if keep.sum()<150 or len(set(ids[keep]))<8:
        r["status"]="SPEED_SUBSET_SUPPORT_STOP";return r
    results={}
    for mode,ff in v2.folds_for(d).items():
        pred=np.full((len(ids),6),np.nan);held=np.zeros(len(ids),bool);rows=[];stops=Counter()
        for tr,te in ff:
            tr2=tr&keep;te2=te&keep
            if te2.sum()<10 or tr2.sum()<50 or len(set(ids[tr2]))<5:stops["support"]+=1;continue
            need(not set(ids[tr2]).intersection(ids[te2]),"identity leakage")
            try:
                a=v2.fit(d,tr,2,30);b=v2.fit(d,tr2,2,30);x,_,_,_=v2.predict(d,te2,2,a);z,_,_,_=v2.predict(d,te2,2,b)
            except ValueError as e:stops[str(e)]+=1;continue
            need(not (held&te2).any(),"double held")
            pred[te2]=np.column_stack([x[:,[0,1,4]],z[:,[0,1,4]]]);held[te2]=True;rows.append({"train_full":int(tr.sum()),"train_speed_qc":int(tr2.sum()),"test":int(te2.sum())})
        if not held.any():results[mode]={"status":"SUPPORT_STOP","stops":dict(stops)};continue
        u=sorted(set(ids[held]));W=np.array([pred[held&(ids==i)].mean(0) for i in u]);rng=np.random.default_rng(20261203);b=rng.integers(len(u),size=(1999,len(u)));names=["E","T0","LG30"];g={}
        for j,m in enumerate(names):
            v=W[:,j]-W[:,j+3];g[m]={"gain_nats":float(v.mean()),"interval":np.quantile(v[b].mean(1),[.025,.975]).tolist(),"positive":int((v>0).sum()),"individuals":len(u)}
        results[mode]={"status":"SCORED" if ((held.sum()==keep.sum()) if mode=="individual" else held.sum()/keep.sum()>=.7 and len(u)>=5) else "SUPPORT_LIMITED","pairs":int(held.sum()),"coverage":float(held.sum()/keep.sum()),"individuals":len(u),"full_train_loss":dict(zip(names,W[:,:3].mean(0).tolist())),"qc_train_loss":dict(zip(names,W[:,3:].mean(0).tolist())),"matched_training_gain":g,"folds":rows,"stops":dict(stops)}
    r["validation"]=results;r["status"]="SPEED_QC_AUDIT_COMPLETE";return r
def main():
    p=argparse.ArgumentParser();p.add_argument("--task",choices=["eidolon_sources","phyllostomus_speed"],required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    try:r=source_audit(a.out) if a.task=="eidolon_sources" else p2023_audit()
    except Exception as e:r={"status":"SOURCE_OR_QC_STOP","error_type":type(e).__name__,"reason":str(e)[:250]}
    v1.write(a.out/"receipt.json",r)
    print("GPS_3D_V4A_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
