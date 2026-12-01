"""V52A: source-pinned African locality census, no ecological outcomes."""
import collections as C
import csv, hashlib, io, json, math, os, re, zipfile
from pathlib import Path
from urllib.parse import quote
import numpy as np
import requests
from pyproj import Transformer
from macro_fd_v51a_polygon_source import norm, pinned_json

OUT=Path("macro_fd_v52a_result.json")
COMMIT="54e8897e91e541e598f01d54058fc4f0cfca6d83"
FILE="data/African Bat Database_Sci Data_Final version 29 Nov 2024.csv"
BLOB="01964c15d5ee9ed2fc6d8f7fc43c3465c85681e9"
GRID_SHA="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f"
ENV_SHA="d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1"
MASK_SHA="885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"

def sha(b):return hashlib.sha256(b).hexdigest()
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V52A",o["status"],flush=True)
def field(s):return re.sub(r"[^a-z0-9]","",str(s).casefold())
def present(s):return str(s or "").strip().casefold() not in {"","na","n/a","nan","none","null","unknown","-","?"}
def year(s):
    if not present(s):return None
    try:v=float(s)
    except (TypeError,ValueError):return None
    return int(v) if math.isfinite(v) and v.is_integer() and 1500<=v<=2024 else None
def number(s):
    try:v=float(s)
    except (TypeError,ValueError):return None
    return v if math.isfinite(v) else None

def artifact(i,h,cap=2*1024**2):
    url=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status();b=bytearray()
        for x in r.iter_content(65536):
            b.extend(x);assert len(b)<=cap
    assert sha(b)==h
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    return z

def source(o):
    url=f"https://raw.githubusercontent.com/kanead/Bat_database/{COMMIT}/{quote(FILE)}"
    with requests.get(url,stream=True,timeout=(20,90)) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c);assert len(b)<=1903337
    assert len(b)==1903337
    assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==BLOB
    try:s=b.decode("utf-8-sig");enc="utf-8-sig"
    except UnicodeDecodeError:s=b.decode("cp1252");enc="cp1252"
    dr=csv.DictReader(io.StringIO(s,newline=""));rows=list(dr);cols=dr.fieldnames
    assert cols and all(None not in r for r in rows)
    o["source"]={"commit":COMMIT,"file":FILE,"blob":BLOB,"sha256":sha(b),"bytes":len(b),"encoding":enc,"columns":cols,"rows":len(rows)}
    names=C.defaultdict(list)
    for col in cols:names[field(col)].append(col)
    required=["family","genus","species","museumnumber","year","latitude","longitude","reference"]
    assert all(len(names[k])==1 for k in required),"source schema ambiguous"
    cols={k:names[k][0] for k in required}
    o["source"]["used_columns"]=cols
    return rows,cols

def inputs(o):
    v50=pinned_json(15391250147,"fd181a49fd0f117f7b5fed50301441d9016c383045d147cbb52040b02ddb3070","macro_fd_v50_result.json","939042f1b020351d678038eed2f76f34ec41ad98d834378d2860b55289b9f6fc")
    v34=pinned_json(15311020232,"94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143","macro_fd_v34_result.json","2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1")
    roster=set(v34["roster"]["joint_names"]);excluded=set(v50["excluded_names"])
    with artifact(15310012081,"81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4") as z:
        assert json.loads(z.read("receipt.json"))["document_sha256"]=="57db901cdf23124ba02355a6b54622ee741c9258707e2400219d9dcb57560f16"
        rows=list(csv.DictReader(io.StringIO(z.read("candidate_table.csv").decode("utf-8-sig"))))
    fam={norm(r["Species"]):r["Family"].strip().casefold() for r in rows}
    assert len(roster)==161 and excluded<=roster and roster<=set(fam)
    assert {s for s in roster if fam[s] in {"rhinolophidae","hipposideridae"} or s.startswith("plecotus_")}==excluded
    with artifact(15396445256,ENV_SHA) as z:raw=z.read("macro_fd_v51b_availability.npz")
    assert sha(raw)==MASK_SHA
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        row,col,rid,t,regions=[a[k].copy() for k in ("row","col","region","transform","regions")]
    assert sha(np.c_[row,col,rid].astype("<i4").tobytes())==GRID_SHA and len(row)==167361
    africa=rid==list(regions).index("Africa")
    cells=set(zip(row[africa].tolist(),col[africa].tolist()))
    assert len(cells)==35895 and t[0]==12000 and t[4]==-12000 and t[1]==t[3]==0
    o["inputs"]={"roster_species":len(roster),"excluded_species":len(excluded),"africa_forest_cells":len(cells),"mask_sha256":MASK_SHA}
    return roster,excluded,fam,cells,t

def census(rows,cols,roster,cells,t):
    attr=C.Counter();names=C.Counter();matched=C.Counter();result=[]
    project=Transformer.from_crs(4326,6933,always_xy=True)
    for r in rows:
        attr["raw"]+=1
        get=lambda k:r[cols[k]]
        sp=norm(str(get("genus"))+" "+str(get("species")))
        if not re.fullmatch(r"[a-z][a-z.-]*_[a-z][a-z.-]*",sp):continue
        attr["exact_binomial_format"]+=1;names[sp]+=1
        if sp not in roster:continue
        attr["roster_match"]+=1;matched[sp]+=1
        yy=year(get("year"))
        if yy is None:continue
        attr["known_year"]+=1
        if not present(get("reference")):continue
        attr["known_reference"]+=1
        lon,lat=number(get("longitude")),number(get("latitude"))
        if lon is None or lat is None or not (-180<=lon<=180 and -90<=lat<=90):continue
        attr["valid_coordinate"]+=1
        if not (-20<=lon<=52 and -35<=lat<35):continue
        attr["africa_box"]+=1
        x,y=project.transform(lon,lat)
        cell=(math.floor((t[5]-y)/12000),math.floor((x-t[2])/12000))
        if cell not in cells:continue
        attr["forest_mask"]+=1
        ref=" ".join(str(get("reference")).strip().split())
        result.append((sp,cell,ref,yy,present(get("museumnumber"))))
    return dict(attr),names,matched,result

def support(records,exclude,fam,cutoff,accession=False):
    eligible=[r for r in records if r[0] not in exclude and r[3]>=cutoff and (r[4] or not accession)]
    labels={(s,c,ref,y) for s,c,ref,y,museum in eligible}
    strata=C.defaultdict(list)
    for s,c,ref,y in labels:strata[(ref,y,c[0]//40,c[1]//40)].append((s,c))
    match=set();active=0
    for (ref,y,br,bc),v in strata.items():
        genus_cells=C.defaultdict(set)
        for s,c in v:genus_cells[s.split("_")[0]].add(c)
        if len(genus_cells)<2:continue
        # A different genus at a different cell is a matched label, not a detection/non-detection.
        all_cells=set().union(*genus_cells.values())
        if len(all_cells)<2:continue
        pairs=[(s,c,ref,y) for s,c in v if any(g!=s.split("_")[0] and (len(cs)>1 or c not in cs) for g,cs in genus_cells.items())]
        if pairs:active+=1;match.update(pairs)
    by=C.defaultdict(list)
    for s,c,ref,y in match:by[s].append((c,ref,y))
    stat={}
    for s,v in sorted(by.items()):
        cc={c for c,ref,y in v};bb={(c[0]//40,c[1]//40) for c in cc};refs={ref for c,ref,y in v}
        stat[s]={"labels":len(v),"cells":len(cc),"blocks":len(bb),"references":len(refs),"pass":len(cc)>=10 and len(bb)>=3 and len(refs)>=2}
    passed={s for s,v in stat.items() if v["pass"]}
    pass_rows=[(s,c,ref,y) for s,c,ref,y in match if s in passed]
    summary={"records_before_dedup":len(eligible),"labels":len(labels),"strata":len(strata),"cross_genus_strata":active,"matched_labels":len(match),"species_with_matched_labels":len(by),"species":len(passed),"genera":len({s.split("_")[0] for s in passed}),"families":len({fam[s] for s in passed}),"blocks":len({(c[0]//40,c[1]//40) for s,c,ref,y in pass_rows}),"references":len({ref for s,c,ref,y in pass_rows}),"species_support":stat,"passing_names":sorted(passed)}
    summary["pass"]=all(summary[k]>=n for k,n in {"species":20,"genera":10,"families":5,"blocks":20,"references":10}.items())
    return summary

def selftest():
    rec=[("a_x",(0,0),"r",2020,True),("b_x",(0,0),"r",2020,True),("a_y",(1,1),"r",2020,True),("b_x",(2,2),"r",2020,False)]
    f={"a_x":"f","a_y":"f","b_x":"g"}
    s=support(rec,set(),f,2010)
    assert s["matched_labels"]==4 and not s["pass"]
    assert support(rec,{"b_x"},f,2010)["matched_labels"]==0
    assert support(rec,set(),f,2010,True)["matched_labels"]==2
    assert year("2020.0")==2020 and year("2025")==None and not present("NA")

def main():
    o={"status":"START","contract":"a2716d54ae282440e9d6eb516fe17a9450b60dc6","scope":"African curated occurrence support only; no biological score"}
    save(o)
    try:
        selftest()
        o["status"]="PINNED_INPUTS";save(o)
        roster,excluded,fam,cells,t=inputs(o)
        o["status"]="SOURCE_ACQUISITION";save(o)
        rows,cols=source(o)
        attr,names,matched,records=census(rows,cols,roster,cells,t)
        o["attrition"]=attr
        o["taxonomy"]={"source_exact_names":len(names),"matched_names":sorted(matched),"matched_species":len(matched),"unmatched_roster":sorted(roster-set(matched))}
        o["support"]={}
        for tag,cut,acc in [("primary_2010_2024",2010,False),("museum_2010_2024",2010,True),("secondary_2000_2024",2000,False),("secondary_all_known_years",1500,False)]:
            o["support"][tag]={"all":support(records,set(),fam,cut,acc),"excluded":support(records,excluded,fam,cut,acc)}
        p=o["support"]["primary_2010_2024"]
        o["primary_support_pass"]=p["all"]["pass"] and p["excluded"]["pass"]
        o["status"]="OBSERVATION_SUPPORT_PASS" if o["primary_support_pass"] else "OBSERVATION_SUPPORT_STOP"
        save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="SOURCE_OR_SCHEMA_STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:200]
        save(o);raise

if __name__=="__main__":main()
