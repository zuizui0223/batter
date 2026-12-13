import json,hashlib,pathlib,requests,urllib.parse,io,zipfile,concurrent.futures
from pathlib import Path
out=Path("dsel1_intake");out.mkdir(exist_ok=True)
sess=requests.Session()
headers={"User-Agent":"batter-research-source-admission/1.0 (public dataset metadata)","Accept":"application/json"}
sources={
 "novella2020":("10.5061/dryad.c59zw3r5s",{"Metadata_Novella-Fernandez_et_al_EcolEvol.rtf","Novella-Fernandez_EcolEvol_Data_file_S1.csv","README_Data_file_S1.rtf","Sample_ID_locations.csv"}),
 "vesterinen2016":("10.5061/dryad.343nd",{"readmap_spp.xlsx","readmap.tab","commands_unix_csc.sh","NautelaMicrosatelliteData.zip"}),
}
def absolute(url):
    u=urllib.parse.urljoin("https://datadryad.org",url)
    assert urllib.parse.urlparse(u).hostname in {"datadryad.org","www.datadryad.org"}
    return u
def getjson(url,dir,name):
    u=absolute(url)
    r=requests.get(u,headers=headers,timeout=(10,45)); print(name,r.status_code,flush=True);r.raise_for_status()
    (dir/(name+".json")).write_bytes(r.content)
    return r.json()
def digest(data,alg):
    return hashlib.new(alg,data).hexdigest()
def process(label,doi,names):
    d=out/label;d.mkdir(exist_ok=True);rec={"doi":doi,"files":[]}
    try:
        obj=getjson("/api/v2/datasets/"+urllib.parse.quote("doi:"+doi,safe=""),d,"dataset")
        verlink=obj.get("_links",{}).get("stash:version",{}).get("href")
        if not verlink:
            vers=obj.get("_links",{}).get("stash:versions",{}).get("href")
            if not vers: raise ValueError("No authoritative version link")
            vobj=getjson(vers,d,"versions")
            vs=vobj["_embedded"]["stash:versions"]
            verlink=vs[0]["_links"]["self"]["href"]
        v=getjson(verlink,d,"version")
        fileslink=v.get("_links",{}).get("stash:files",{}).get("href")
        if not fileslink: raise ValueError("No authoritative file listing")
        files=[];i=0
        while fileslink:
            fo=getjson(fileslink,d,f"files_{i}")
            files.extend(fo.get("_embedded",{}).get("stash:files",[]))
            fileslink=fo.get("_links",{}).get("next",{}).get("href");i+=1
            if i>20:raise ValueError("pagination bound")
        for f in files:
            path=f.get("path","");n=Path(path).name
            row={"path":path,"size":f.get("size"),"digest":f.get("digest"),"digestType":f.get("digestType"),"status":"NOT_SELECTED"}
            if n in names:
                size=f.get("size")
                if not isinstance(size,int) or size>20_000_000:row["status"]="SIZE_STOP"
                else:
                    href=f.get("_links",{}).get("stash:download",{}).get("href")
                    if not href:row["status"]="NO_PUBLIC_DOWNLOAD_LINK"
                    else:
                        try:
                            r=requests.get(absolute(href),headers={"User-Agent":headers["User-Agent"]},timeout=(10,60))
                            row["http_status"]=r.status_code
                            if r.status_code!=200:row["status"]="HTTP_STOP"
                            else:
                                data=r.content;row["actual_bytes"]=len(data);row["sha256"]=digest(data,"sha256")
                                if len(data)!=size:row["status"]="SIZE_MISMATCH"
                                else:
                                    dtype=str(f.get("digestType","")).lower().replace("-","")
                                    expected=f.get("digest")
                                    if expected and dtype in hashlib.algorithms_available and digest(data,dtype)!=expected:row["status"]="HASH_MISMATCH"
                                    else:
                                        row["status"]="VERIFIED_BYTES" if expected and dtype in hashlib.algorithms_available else "SIZE_MATCH_HASH_COMPUTED"
                                        if n.endswith((".zip",".xlsx")):
                                            with zipfile.ZipFile(io.BytesIO(data)) as z:
                                                if z.testzip() is not None:raise ValueError("CRC failed")
                                                row["zip_members"]=len(z.namelist())
                                        (d/n).write_bytes(data)
                        except Exception as e:row["status"]="DOWNLOAD_ERROR";row["error"]=str(e)[:200]
            rec["files"].append(row)
        rec["manifest_files"]=len(files)
    except Exception as e:rec["error"]=str(e)[:300]
    (d/"receipt.json").write_text(json.dumps(rec,indent=2))
    return label,rec
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    res=dict(ex.map(lambda x:process(x[0],*x[1]),sources.items()))
(out/"summary.json").write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2),flush=True)
