"""B3: independent published prey network and source codebook audit."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys, json, hashlib, io, zipfile, re, itertools, xml.etree.ElementTree as ET
import pandas as pd
from striprtf.striprtf import rtf_to_text
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prey_functional_access"))
from intake import get, checksum, schema

OUT=Path("prey-b3")
REST="https://www.ebi.ac.uk/europepmc/webservices/rest/"
TRAIT_URL="https://data-package.ceh.ac.uk/data/8f9bb7c8-42b6-46f3-9718-84755810be7a.zip"
PINS={"micro":"30b1d67ce2821c63ac8c74bc5efcfcc9a543e1cfa2efcffef8313113ef7e01a2","macro":"a9a5f5ac7862ae9a9bc4ac1e8dbd8bc61440a701211b0545475468c70aa1cced"}
SPECIES={"Md":"Myotis daubentonii","En":"Eptesicus nilssonii","Mb":"Myotis brandtii","Mm":"Myotis mystacinus","Pa":"Plecotus auritus"}
EXPECTED={"Md":340,"En":301,"Mb":329,"Mm":105,"Pa":277}
EU14={"Eptesicus serotinus","Myotis nattereri","Myotis myotis","Myotis daubentonii","Myotis emarginatus","Vespertilio murinus","Rhinolophus hipposideros","Rhinolophus ferrumequinum","Pipistrellus kuhlii","Pipistrellus nathusii","Plecotus auritus","Nyctalus leisleri","Nyctalus noctula","Myotis mystacinus"}
def txt(x):
    return " ".join("".join(x.itertext()).split()) if x is not None else ""
def norm(s):
    return " ".join(str(s).split())
def binomial(s):
    return bool(re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",s)) and not s.endswith((" sp"," spp"," cf"," aff"))
def xml(pmc):
    b,_,_=get(REST+pmc+"/fullTextXML")
    return ET.fromstring(b),checksum(b)
def prey_traits():
    b,_,_=get(TRAIT_URL); result={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for k,h in PINS.items():
            name="data/"+k+"moth_traits_landspaes_2023.csv"
            assert z.getinfo(name).file_size<1000000
            v=z.read(name); assert hashlib.sha256(v).hexdigest()==h
            d=pd.read_csv(io.BytesIO(v),encoding="cp1252",dtype=str)
            f="FW_len_average" if k=="micro" else "FW_length_average"
            for n,x in zip(d.Scientific_name,pd.to_numeric(d[f],errors="coerce")):
                n=norm(n); assert n not in result
                result[n]=float(x) if pd.notna(x) and x>0 else None
    assert len(result)==1013
    return result
def vesterinen():
    root,sha=xml("PMC6262732")
    tables=[t for t in root.iter("table-wrap") if re.fullmatch(r"Table\s*2\.?",txt(t.find("label")),re.I)]
    if len(tables)!=1:
        raise ValueError("expected one Table 2, labels="+str([txt(t.find("label")) for t in root.iter("table-wrap")]))
    t=tables[0]
    heads=[[txt(c) for c in tr if c.tag in ("th","td")] for tr in t.findall(".//thead/tr")]
    if not any(h[-5:]==list(SPECIES) for h in heads):
        raise ValueError("unexpected headers "+str(heads))
    data=[]; leps=False; sections=[]; weird=[]
    # Only section names with first five cells empty outside text are used. 
    for tr in t.findall(".//tbody/tr"):
        cells=[txt(c) for c in tr if c.tag in ("th","td")]
        if len(cells)==7 and re.fullmatch(r"\d+",cells[0]):
            if any(v not in ("0","1") for v in cells[2:]):
                raise ValueError("nonbinary row "+str(cells))
            data.append({"id":int(cells[0]),"prey":cells[1],"lepidoptera":leps,**{s:int(v) for s,v in zip(SPECIES,cells[2:])}})
        else:
            non=[c for c in cells if c]
            if len(non)==1:
                label=non[0];sections.append({"after_id":data[-1]["id"] if data else 0,"name":label})
                if label.lower()=="lepidoptera": leps=True
                # Known orders after Lepidoptera in the source's alphabetical sequence.
                elif label.lower() in {"mecoptera","neuroptera","odonata","orthoptera","plecoptera","psocoptera","raphidioptera","siphonaptera","thysanoptera","trichoptera","diptera","hymenoptera","hemiptera","coleoptera","blattodea","ephemeroptera"}: leps=False
            elif non: weird.append(cells)
    d=pd.DataFrame(data)
    checks={"n":len(d),"unique_ids":int(d.id.nunique()) if len(d) else 0,
        "sums":{s:int(d[s].sum()) for s in SPECIES} if len(d) else {},
        "lepidoptera_rows":int(d.lepidoptera.sum()) if len(d) else 0,"headers":heads,"sections":sections,"unparsed":weird[:10]}
    if len(d)!=547 or list(d.id)!=list(range(1,548)) or checks["sums"]!=EXPECTED or weird:
        return {"status":"STOP_TABLE_RECONCILIATION","source":sha,"checks":checks}
    # Ensure section contains exactly one Lepidoptera header and a subsequent order boundary.
    assert sum(s["name"].lower()=="lepidoptera" for s in sections)==1 and 0<checks["lepidoptera_rows"]<547
    traits=prey_traits()
    d["resolved"]=d.prey.map(binomial)
    d["match"]=d.prey.isin(traits)&d.lepidoptera&d.resolved
    d["forewing"]=d.prey.map(traits).where(d.match)
    # Preserve an independently checkable compact extract in workflow artifact.
    d.to_csv(OUT/"vesterinen_table2.csv",index=False)
    summaries=[]
    for s,name in SPECIES.items():
        v=d[d[s].eq(1)]; l=v[v.lepidoptera]; r=l[l.resolved]; m=r[r.match]
        f=m.drop_duplicates("prey").forewing.dropna()
        summaries.append({"predator":name,"primary":s!="Mm","prey_units":len(v),"lepidoptera_units":len(l),
            "resolved_lepidoptera_names":int(r.prey.nunique()),"matched_moth_names":int(m.prey.nunique()),
            "forewing_names":len(f),"mean_forewing":float(f.mean()) if len(f) else None})
    pairs=[]
    subsets={"all_units":d,"lepidoptera_units":d[d.lepidoptera],
             "resolved_lepidoptera":d[d.lepidoptera&d.resolved]}
    for a,b in itertools.combinations(SPECIES,2):
        row={"a":SPECIES[a],"b":SPECIES[b],"primary":"Mm" not in (a,b),"metrics":{}}
        for k,v in subsets.items():
            # Resolved binomials collapsed by name rather than molecular unit.
            c=v.groupby("prey")[[a,b]].max() if k=="resolved_lepidoptera" else v[[a,b]]
            inter=int((c[a].eq(1)&c[b].eq(1)).sum())
            union=int((c[a].eq(1)|c[b].eq(1)).sum())
            row["metrics"][k]={"shared":inter,"union":union,"jaccard_distance":1-inter/union if union else None}
        pairs.append(row)
    matched=sorted(set(SPECIES.values())&EU14)
    return {"status":"COMPLETE_DESCRIPTIVE","source":sha,"checks":checks,"summaries":summaries,"pairs":pairs,
            "r50_gate":{"matched_species_all":matched,"primary_matched":sorted(set(matched)-{SPECIES["Mm"]}),"admitted":False}}
def codebook():
    b,_,_=get("https://data-package.ceh.ac.uk/sd/8f9bb7c8-42b6-46f3-9718-84755810be7a.zip")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        n="supporting-documents/moth_traits_landspaes_project_supporting_information_2023.rtf"
        assert z.getinfo(n).file_size<1000000
        r=z.read(n)
    t=rtf_to_text(r.decode("cp1252",errors="strict"))
    lines=[norm(x) for x in t.splitlines() if norm(x)]
    sel={j for i,x in enumerate(lines) if re.search(r"blank|empty|missing|absence|present|nocturnal|diurnal|AP_|LandSpAES_record|activity period|forewing|binary|coded",x,re.I) for j in range(max(0,i-1),min(len(lines),i+2))}
    (OUT/"codebook_excerpt.txt").write_text("\n".join(lines[i] for i in sorted(sel)),encoding="utf8")
    return {"status":"ACQUIRED_CODEBOOK","rtf":checksum(r),"archive":checksum(b),"n_lines":len(lines),
            "excerpt":"\n".join(lines[i] for i in sorted(sel))[:11000]}
def docx_schema(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        n="word/document.xml";assert z.getinfo(n).file_size<4*1024*1024
        root=ET.fromstring(z.read(n))
    ns="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    tables=[]
    for t in root.iter(ns+"tbl"):
        rows=[]
        for tr in t.findall(ns+"tr"):
            rows.append([" ".join("".join(x.text or "" for x in c.iter(ns+"t")).split()) for c in tr.findall(ns+"tc")])
        tables.append({"n_rows":len(rows),"first_rows":rows[:2]})
    return {"tables":tables}
def supp(pmc):
    b,_,_=get(REST+pmc+"/supplementaryFiles")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        if sum(x.file_size for x in z.infolist())>24*1024*1024: raise ValueError("archive expansion cap")
        rows=[]
        for x in z.infolist():
            n=x.filename;r={"name":n,"size":x.file_size}
            if n.lower().endswith((".xlsx",".csv",".tsv",".txt",".docx")):
                v=z.read(x);r.update(checksum(v))
                try:r["schema"]=docx_schema(v) if n.lower().endswith(".docx") else schema(v,n)
                except Exception as e:r["schema_error"]=str(e)
            rows.append(r)
    return {"status":"ACQUIRED_SUPPLEMENT","archive":checksum(b),"members":rows}
def alberdi():
    root,sha=xml("PMC7052159")
    links=[]
    for e in root.iter():
        if e.tag in ("supplementary-material","ext-link","media"):
            href=e.get("{http://www.w3.org/1999/xlink}href")
            if href and (e.tag!="ext-link" or re.search(r"github|zenodo|figshare|dryad",href,re.I)):
                links.append({"tag":e.tag,"href":href,"text":txt(e)[:300]})
    return {"status":"ACQUIRED_METADATA","source":sha,"links":links}
SOURCES={"vesterinen":vesterinen,"codebook":codebook,"mata_supp":lambda:supp("PMC9285058"),"alberdi":alberdi}
def run(k):
    try:return k,SOURCES[k]()
    except Exception as e:return k,{"status":"STOP_SOURCE","error":str(e)[:1500]}
if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        result=dict(pool.map(run,SOURCES))
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
    for k,v in result.items():
        if k=="vesterinen" and "checks" in v:
            v={**v,"checks":{**v["checks"],"sections":v["checks"]["sections"][:12]}}
        print(k,json.dumps(v,ensure_ascii=False,allow_nan=False)[:25000],flush=True)
