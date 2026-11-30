"""V51A: pinned alternative polygon archive admission, no biological outcomes."""
import csv, hashlib, io, json, os, re, shutil, sqlite3, subprocess, zipfile, zlib
from pathlib import Path
from urllib.parse import urlparse
import requests

OUT=Path("macro_fd_v51a_result.json")
REC=6644198
META="mdd_spList_wFamilieswOrders_mapped_6362species.csv"
MAP="MDD_Chiroptera.zip"
MD5={META:"4a800c367f7f8d767779d2f68df40f93",MAP:"3ecf49e018f4ab9654e22258776076fc"}
GIB=1024**3
SOURCE_SHA={META:"af5ec5a53f9f1c241bc06d1dc5e2b4521627589bddd9ee7dd17bec301597ff84",MAP:"4657ad9fb91741405e5ae56ff72561aa23a834ac6a5c677d7e3c3790a6598392"}

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V51A",o["status"],flush=True)

def norm(x):return "_".join(str(x).strip().casefold().replace("_"," ").split())
def field(x):return re.sub(r"[^a-z0-9]","",str(x).casefold())

def pinned_json(id,zipsha,member,sha):
    with requests.get(f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{id}/zip",headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status();b=bytearray()
        for chunk in r.iter_content(65536):
            b.extend(chunk);assert len(b)<2*1024**2
    assert hashlib.sha256(b).hexdigest()==zipsha
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        a=z.read(member)
    assert hashlib.sha256(a).hexdigest()==sha
    return json.loads(a)

def fetch(entry,path,cap):
    size=int(entry["size"]);assert 0<size<=cap
    assert entry["checksum"]=="md5:"+MD5[path.name]
    url=entry["links"].get("self") or entry["links"]["download"]
    assert urlparse(url).scheme=="https" and urlparse(url).hostname in {"zenodo.org","www.zenodo.org"}
    n=0;h=hashlib.sha256();m=hashlib.md5()
    with requests.get(url,stream=True,timeout=(30,120)) as r:
        r.raise_for_status()
        assert urlparse(r.url).scheme=="https"
        with path.open("wb") as f:
            for b in r.iter_content(1024**2):
                n+=len(b);assert n<=size
                f.write(b);h.update(b);m.update(b)
                if path.name==MAP and n//(256*1024**2)!=(n-len(b))//(256*1024**2):print("V51A bytes",n,flush=True)
    assert n==size and m.hexdigest()==MD5[path.name] and h.hexdigest()==SOURCE_SHA[path.name]
    return {"bytes":n,"md5":m.hexdigest(),"sha256":h.hexdigest()}

def names_from(rows,cols):
    # Prefer semantically explicit full scientific-name labels, not highest roster overlap.
    labels={"sciname","scientificname","scientificname12","mddsciname","mddscientificname","mddname","binomial","mddbinomial","speciesname","speciesbinomial","mddspecies","scientificnamev12"}
    hits=[c for c in cols if field(c) in labels]
    candidates=[]
    for c in hits:
        a=[norm(r[c]) for r in rows]
        if all(re.fullmatch(r"[a-z][a-z.-]*_[a-z][a-z.-]*",s) for s in a):candidates.append((c,a))
    if not candidates:
        # Explicit genus + species epithet columns only.
        g=[c for c in cols if field(c)=="genus"]
        s=[c for c in cols if field(c) in {"species","specificepithet"}]
        if len(g)==1 and len(s)==1:
            a=[norm(r[g[0]]+" "+r[s[0]]) for r in rows]
            if all(re.fullmatch(r"[a-z][a-z.-]*_[a-z][a-z.-]*",x) for x in a):candidates.append((g[0]+"+"+s[0],a))
    if not candidates:return None,None
    if any(a!=candidates[0][1] for c,a in candidates):return None,None
    return [c for c,a in candidates],candidates[0][1]

def main():
    o={"status":"START","source_doi":"10.5281/zenodo.6644198","contract":"bc07ee6949f954d4f6cc0c9c5422abbbe9ff177f","repair":"85e15f82ceeefeba6306e64ef3327bf1c50868da","scope":"source only; no ecological predictions"}
    try:
        v34=pinned_json(15311020232,"94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143","macro_fd_v34_result.json","2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1")
        v50=pinned_json(15391250147,"fd181a49fd0f117f7b5fed50301441d9016c383045d147cbb52040b02ddb3070","macro_fd_v50_result.json","939042f1b020351d678038eed2f76f34ec41ad98d834378d2860b55289b9f6fc")
        roster=set(v34["roster"]["joint_names"]);excluded=set(v50["excluded_names"])
        assert len(roster)==161 and excluded<=roster and v50["status"]=="FROZEN_SUPPORT_STOP"
        o["status"]="ZENODO_METADATA";save(o)
        r=requests.get(f"https://zenodo.org/api/records/{REC}",timeout=(20,60));r.raise_for_status()
        rec=r.json();assert int(rec["id"])==REC and rec["doi"]=="10.5281/zenodo.6644198"
        entries={f["key"]:f for f in rec["files"]}
        for n in (META,MAP):assert entries[n]["checksum"]=="md5:"+MD5[n]
        o["record"]={"id":REC,"doi":rec["doi"],"license":rec.get("metadata",{}).get("license"),"files":{n:{"size":entries[n]["size"],"checksum":entries[n]["checksum"]} for n in (META,MAP)}}
        o["metadata_receipt"]=fetch(entries[META],Path(META),10*1024**2)
        with open(META,encoding="utf-8-sig",newline="") as f:
            dr=csv.DictReader(f);cols=dr.fieldnames;rows=list(dr)
        o["schema"]={"columns":cols,"rows":len(rows)}
        used,names=names_from(rows,cols)
        if names is None:
            o["status"]="METADATA_SCHEMA_STOP";save(o);return
        o["schema"]["name_columns"]=used
        if len(rows)!=6362 or len(set(names))!=6362:
            o["status"]="METADATA_UNIQUENESS_STOP";save(o);return
        match=roster&set(names);reduced=match-excluded
        def counts(s):return {"species":len(s),"genera":len({x.split("_")[0] for x in s})}
        o["taxonomic_support"]={"matched":counts(match),"excluded":counts(reduced),"matched_names":sorted(match),"unmatched_names":sorted(roster-match),"matched_excluded_names":sorted(match&excluded)}
        if any(counts(s)["species"]<40 or counts(s)["genera"]<20 for s in (match,reduced)):
            o["status"]="TAXONOMIC_SUPPORT_STOP";save(o);return
        assert counts(match)=={"species":160,"genera":71} and counts(reduced)=={"species":120,"genera":65}
        assert roster-match=={"hipposideros_commersoni"}
        o["status"]="TAXONOMIC_SUPPORT_PASS";save(o)
        size=int(entries[MAP]["size"])
        if size>3.5*GIB or shutil.disk_usage(".").free<size+GIB:
            o["status"]="DISK_OR_ARCHIVE_CAP_STOP";save(o);return
        o["status"]="POLYGON_ARCHIVE_ACQUISITION";save(o)
        o["archive_receipt"]=fetch(entries[MAP],Path(MAP),int(3.5*GIB))
        with zipfile.ZipFile(MAP) as z:
            inv=[{"name":i.filename,"bytes":i.file_size,"compressed":i.compress_size,"crc32":f"{i.CRC:08x}","compression_method":i.compress_type} for i in z.infolist()]
            o["members"]=inv
            gp=[i for i in z.infolist() if not i.is_dir() and Path(i.filename).suffix.casefold() in {".gpkg",".gpg"}]
            if len(gp)!=1:
                o["status"]="GEOPACKAGE_MEMBER_STOP";save(o);return
            i=gp[0]
            if i.file_size+GIB>shutil.disk_usage(".").free:
                o["status"]="EXTRACTION_DISK_STOP";save(o);return
            assert i.filename=="Chiroptera/MDD_Chiroptera.gpkg" and i.file_size==6393184256 and i.compress_size==2863006779 and i.CRC==0xfbc6a3aa
            exe=shutil.which("7zz") or shutil.which("7z")
            assert exe is not None,"7-Zip extractor unavailable"
            version=subprocess.check_output([exe,"i"],text=True,timeout=30).splitlines()[:4]
            o["extractor"]={"program":Path(exe).name,"version":version,"compression_method":i.compress_type}
            o["status"]="VERIFIED_ARCHIVE_EXTRACTION";save(o)
            p=Path("v51a_source.gpkg");h=hashlib.sha256();crc=0;n=0
            with open("v51a_extract_stderr.txt","wb") as err,p.open("wb") as f:
                proc=subprocess.Popen([exe,"x","-so","-bd","-bsp0","-bse2",MAP,i.filename],stdout=subprocess.PIPE,stderr=err)
                try:
                    with proc.stdout as src:
                        while b:=src.read(1024**2):
                            n+=len(b);assert n<=i.file_size,"extracted bytes exceed pinned size"
                            f.write(b);h.update(b);crc=zlib.crc32(b,crc)
                    rc=proc.wait(timeout=60)
                finally:
                    if proc.poll() is None:proc.kill();proc.wait()
            o["extraction"]={"exit_code":rc,"bytes":n,"crc32":f"{crc:08x}","stderr":Path("v51a_extract_stderr.txt").read_text(errors="replace")[-2000:]}
            assert rc==0 and n==p.stat().st_size==i.file_size and crc==i.CRC,"7-Zip output or CRC mismatch"
        o["geopackage_receipt"]={"member":i.filename,"bytes":i.file_size,"sha256":h.hexdigest(),"crc_verified":True}
        with sqlite3.connect("file:"+str(p.resolve())+"?mode=ro",uri=True) as c:
            t=c.execute("select table_name,data_type,identifier,srs_id from gpkg_contents").fetchall()
            geo=c.execute("select table_name,column_name,geometry_type_name,srs_id,z,m from gpkg_geometry_columns").fetchall()
            schema={}
            for name,kind,identifier,srs in t:
                q='"'+name.replace('"','""')+'"'
                schema[name]={"type":kind,"columns":[list(row) for row in c.execute("pragma table_info("+q+")")]}
                if kind=="features":schema[name]["rows"]=c.execute("select count(*) from "+q).fetchone()[0]
        o["geopackage_schema"]={"contents":t,"geometry_columns":geo,"tables":schema}
        o["status"]="SOURCE_SCHEMA_COMPLETE";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="SOURCE_STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,sqlite3.Error)):o["validation"]=str(e)[:200]
        save(o);raise
if __name__=="__main__":main()
