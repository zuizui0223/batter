"""FG9: direct-source acquisition with original checksum and support audit. No ecological fitting."""
import csv,io,zipfile,hashlib,json,sys,re,urllib.request
from pathlib import Path
import openpyxl
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not x:raise ValueError(m)
def norm(s):return " ".join(str(s or "").strip().casefold().replace("_"," ").split())
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,indent=2,default=str)
def arc(p,h):
    b=p.read_bytes();req(sha(b)==h,"ZIP hash "+p.name);z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,"CRC");return z
def member(z,n):
    a=[x for x in z.namelist() if Path(x).name==n];req(len(a)==1,n);return z.read(a[0])
def rows(z,n):return list(csv.DictReader(io.StringIO(member(z,n).decode("utf-8-sig"))))
z=arc(ROOT/"fg8.zip","8a5ab30ccb1d7dcf1997dc82a4489cc2fcdeba1e21b56e3abffeb2f9fa070976")
P=rows(z,"plant_trait_ledger.csv");req(len(P)==170,"fixed food roster")
nameid={norm(r["taxon_name"]):r["id"] for r in P};req(len(nameid)==170,"unique names")
F=arc(Path(__file__).with_name("fg6_frozen_inputs.zip"),"f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e")
food=rows(F,"external_food_sets.csv")
food=[r for r in food if r["arm"]=="expanded7" and r["frame"]=="broad" and r["level2"]=="84"]
roster=sorted(set(r["bat"] for r in food));req(len(roster)==7,"held84 seven bats")
def fetch(url,n,md5=None,cap=8*1024**2):
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"FG9 academic data retrieval"}),timeout=30) as r:
            raw=r.read(cap+1);ct=r.headers.get("Content-Type","");status=r.status
        req(len(raw)<=cap,"file size bound")
        req(not raw.lstrip().lower().startswith((b"<!doctype html",b"<html")),"HTML instead of source")
        if md5:req(hashlib.md5(raw).hexdigest()==md5,"publisher MD5")
        (OUT/n).write_bytes(raw)
        return {"status":"PASS","url":url,"bytes":len(raw),"sha256":sha(raw),"content_type":ct,"http_status":status}
    except Exception as e:return {"status":"SOURCE_STOP","url":url,"error":str(e)}
report={"stage":"FG9","no_bat_range_outcome_read":True,"no_ecological_fit":True,"sources":{}}
base="https://zenodo.org/records/7983208/files/"
for n,md5 in [("Paixaoetal2023_Drayad.xlsx","2eec6ca3e3f7a0cd6c6a8f275eac49b8"),("README.md","1fa7301f843a0be6a92e5a0708d658a2")]:
    report["sources"][n]=fetch(base+n+"?download=1",n,md5)
if report["sources"]["Paixaoetal2023_Drayad.xlsx"]["status"]=="PASS":
    wb=openpyxl.load_workbook(OUT/"Paixaoetal2023_Drayad.xlsx",read_only=True,data_only=True)
    tabs=[]
    for idx,s in enumerate(wb):
        a=list(s.values);path=OUT/("paixao_sheet_"+str(idx)+".csv")
        with path.open("w",newline="",encoding="utf-8") as f:csv.writer(f).writerows(a)
        tabs.append({"sheet":s.title,"rows":len(a),"columns":s.max_column,"first_6_rows":a[:6],"file":path.name})
    report["workbook"]=tabs
# Table 3 exact published fruit height, deliberately sampled extrema along shoots, not standing abundance.
flowers=[("Tarenaya spinosa",30,60,.66,.4),("Bauhinia pentandra",29,58,1.14,.59),("Harpochilus nessianus",30,60,1.45,.63),("Neocalyptrocalyx longifolium",10,30,1.53,1.1),("Mimosa lewisii",18,36,1.82,.7),("Crataeva tapia",4,39,3.7,1.44),("Pachira aquatica",7,35,3.61,1.14)]
with (OUT/"flowers_up_table3.csv").open("w",newline="") as f:
    w=csv.writer(f);w.writerow(["literal_plant","individual_n","sampled_fruits_n","mean_height_m","sd_height_m","exact_food_id","sampling","doi"])
    for n,p,k,h,s in flowers:w.writerow([n,p,k,h,s,nameid.get(norm(n),""),"targeted minimum/maximum or varying shoot fruit heights, not fruit availability","10.1093/aob/mcz116"])
report["flowers_up"]={"taxa":7,"individuals":sum(x[1] for x in flowers),"sampled_fruits":sum(x[2] for x in flowers),"matched_food_names":[x[0] for x in flowers if norm(x[0]) in nameid]}
# Public literature inventory; no raw observations or fruit-height classification inferred from metadata.
report["sources"]["mendoza.tsv"]=fetch("https://doi.pangaea.de/10.1594/PANGAEA.869646?format=textfile","mendoza.tsv",cap=2*1024**2)
if report["sources"]["mendoza.tsv"]["status"]=="PASS":
    txt=(OUT/"mendoza.tsv").read_text(encoding="utf-8-sig")
    lines=txt.splitlines();idx=next((i for i,s in enumerate(lines) if s.startswith("ID\t") or s.startswith("ID [") or s.startswith("Identification\t")),None)
    if idx is not None:
        data=list(csv.DictReader(lines[idx:],delimiter="\t"));fields=list(data[0]);report["inventory"]={"columns":fields,"rows":len(data),"first_rows":data[:2]}
    else:report["inventory"]={"status":"schema_review_needed","last_header_candidates":[s[:600] for s in lines if "\t" in s][:5]}
report["fixed_held84_food_counts"]={s:len({r["accepted_id"] for r in food if r["bat"]==s}) for s in roster}
(OUT/"intake.json").write_text(dump(report)+"\n")
print("FG9_INTAKE",dump(report),flush=True)
if report["sources"]["README.md"]["status"]=="PASS":print("FG9_README", (OUT/"README.md").read_text()[:16000],flush=True)
