"""FD13: bounded retrieval from verified public Zenodo records."""
import pathlib,hashlib,json,requests,urllib.parse
p=pathlib.Path("fd13_intake");p.mkdir(exist_ok=True);raw=p/"raw";raw.mkdir(exist_ok=True)
S=requests.Session();S.headers.update({"User-Agent":"vertical-FD-source-audit/1.0 academic reproducibility","Accept-Encoding":"identity"})
R={"records":[],"errors":[],"metadata":{}}
def save(): (p/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False))
def get(url,cap=5*1024*1024):
    assert urllib.parse.urlparse(url).scheme=="https"
    with S.get(url,timeout=(10,30),stream=True) as r:
        r.raise_for_status(); b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError("cap")
        return bytes(b),r.url
sources={
"madagascar":(12731904,{"Table A4.2 - v02 TuneuCorral et al. 2024.xlsx":"ce0991bf8ea99d85f84990e41bdc2944"}),
"batpest":(7821119,{"TuneuCorral etal 2023_BatPest_1.0.1.csv":"d0369dc7d2362febb1a75f340e348218"}),
"lance":(6631636,{"FtDrumNY_16SrRNA_bat_identification_sequences_by_sample.csv":"1adafa376371854a8afe828a3fd5c6ee","FtDrumNY_16SrRNA_prey_sequences_by_sample_and_prey_taxon.csv":"0c3ce83ce2f61f0db6baad3f3081fe8e","FtDrumNY_18SrRNA_prey_sequences_by_sample_and_prey_taxon.csv":"94bfdf8857a5c633483fb49aa6f7ab17","FtHuachucaAZ_16SrRNA_bat_identification_sequences_by_sample.csv":"8d23d855c73e50b17bacbb17f00bb12b","FtHuachucaAZ_16SrRNA_prey_sequences_by_sample_and_prey_taxon.csv":"4145867bb9d1c26e4e8c5c1e0ad56831","FtHuachucaAZ_18SrRNA_prey_sequences_by_sample_and_prey_taxon.csv":"9bf44bca096718d52e03eea0e27fcbe3","README_multifaceted_DNA_metabarcoding_bat_guano.txt":"81f38d8f422aa368d80c3c72d258013e"})}
for source,(rid,pins) in sources.items():
    try:
        meta=json.loads(get("https://zenodo.org/api/records/"+str(rid))[0])
        R["metadata"][source]={"id":rid,"doi":meta.get("doi"),"title":meta.get("metadata",{}).get("title"),"files":meta.get("files",[])};save()
        fs={x["key"]:x for x in meta["files"]}
        for name,md5 in pins.items():
            try:
                f=fs[name];assert f["checksum"]=="md5:"+md5
                b,url=get(f["links"]["self"]);assert len(b)==f["size"] and hashlib.md5(b).hexdigest()==md5
                file=source+"__"+name;(raw/file).write_bytes(b)
                R["records"].append({"source":source,"name":name,"file":file,"bytes":len(b),"md5":md5,"sha256":hashlib.sha256(b).hexdigest(),"url":url});save()
            except Exception as e:R["errors"].append({"source":source,"file":name,"error":str(e)[:300]});save()
    except Exception as e:R["errors"].append({"source":source,"error":str(e)[:300]});save()
R["status"]="INTAKE_ONLY";save()
print(json.dumps({"records":R["records"],"errors":R["errors"]},indent=2))
