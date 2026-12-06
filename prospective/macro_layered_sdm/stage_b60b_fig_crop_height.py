"""B60B source-only recovery of tabulated actual fig crop heights; no image/plot digitization."""
from pathlib import Path
import hashlib,io,json,re,subprocess,sys,zipfile
import requests,pandas as pd,fitz
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def req(x,m):
    if not bool(x):raise ValueError(m)
def member(f,pin,n):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,"CRC")
        a=[x for x in z.namelist() if x.endswith(n)];req(len(a)==1,n);return z.read(a[0])
urls=["https://underthebanyan.blog/wp-content/uploads/2010/08/shanahanthesis.pdf","https://borneoficus.info/wp-content/uploads/2018/06/Shanahan-PHD-2000-Ficus-Seed-Dispersal-Guilds.pdf"]
events=[];pdfs=[]
for u in urls:
    try:
        r=requests.get(u,timeout=40);b=r.content;events.append({"url":u,"http":r.status_code,"bytes":len(b),"sha256":sha(b),"content_type":r.headers.get("Content-Type","")})
        if r.ok and b.startswith(b"%PDF"):
            d=fitz.open(stream=b,filetype="pdf")
            if len(d)==130 and "SHANAHAN" in d[0].get_text().upper():
                pdfs.append((u,b))
            d.close()
    except requests.RequestException as e:events.append({"url":u,"error":str(e)})
out={"stage":"B60B","effect_scoring":False,"requests":events,"status":"SOURCE_STOP"}
def emit():
    (OUT/"result.json").write_text(json.dumps(out,indent=2,ensure_ascii=False));print("B60B_RESULT",json.dumps(out,ensure_ascii=False),flush=True)
if not pdfs:emit();sys.exit(0)
u,b=pdfs[0];p=OUT/"shanahan_thesis.pdf";p.write_bytes(b)
d=fitz.open(p)
out["source"]={"url":u,"sha256":sha(b),"pages":len(d),"alternate_same_bytes":len(pdfs)>1 and sha(pdfs[1][1])==sha(b)}
# Text parser 1: layout-preserving Poppler; parser 2: independent PyMuPDF words grouped by page y.
for idx in [17,19,20,72]:
    layout=subprocess.check_output(["pdftotext","-f",str(idx+1),"-l",str(idx+1),"-layout",str(p),"-"],text=True)
    (OUT/f"page_{idx+1}_poppler.txt").write_text(layout)
    pg=d[idx];words=pg.get_text("words")
    groups=[]
    for w in sorted(words,key=lambda x:(x[1],x[0])):
        if not groups or abs(w[1]-groups[-1][0][1])>1.8:groups.append([w])
        else:groups[-1].append(w)
    lines=[" ".join(v[4] for v in sorted(g,key=lambda x:x[0])) for g in groups]
    (OUT/f"page_{idx+1}_pymupdf.txt").write_text("\n".join(lines))
    pg.get_pixmap(matrix=fitz.Matrix(2,2),alpha=False).save(OUT/f"page_{idx+1}.png")
def parse(lines):
    rows=[]
    for line in lines.splitlines():
        s=" ".join(line.strip().split())
        m=re.match(r"^F\.\s+(.+?)\s+(axillary|cauliflory|geocarpic)\s+(.+)$",s,re.I)
        if not m:continue
        # Table 3.2 columns end in synchrony%, minimum, maximum, crop-height index.
        t=m.group(3).split()
        if len(t)<6:continue
        vals=t[-4:]
        if not all(re.fullmatch(r"\d+(?:\.\d+)?",v) for v in vals):continue
        syn,lo,hi,idx=map(float,vals)
        raw=m.group(1).strip();name="ficus "+raw.rstrip(".").casefold()
        ok=bool(re.fullmatch(r"ficus [a-z][a-z-]+",name)) and not any(x in raw.casefold().split() for x in ["near","cf.","aff."])
        req(0<=lo<=hi and 0<=syn<=100,"height or synchrony")
        rows.append({"literal_name":raw,"plant":name,"strict_name":ok,"placement":m.group(2).casefold(),"min_crop_m":lo,"max_crop_m":hi,"midpoint_crop_m":(lo+hi)/2,"synchrony_pct":syn,"crop_height_index":idx})
    return pd.DataFrame(rows)
a=parse((OUT/"page_20_poppler.txt").read_text());c=parse((OUT/"page_20_pymupdf.txt").read_text())
a.to_csv(OUT/"poppler_crop_rows.csv",index=False);c.to_csv(OUT/"pymupdf_crop_rows.csv",index=False)
out.update(poppler_rows=len(a),pymupdf_rows=len(c),visual_review_pending=True)
print("B60B_LAYOUT", (OUT/"page_20_poppler.txt").read_text(),flush=True)
if len(a)!=43 or len(c)!=43:
    out["status"]="TABLE_EXTRACTION_STOP";emit();sys.exit(0)
if not a.sort_values("literal_name").reset_index(drop=True).equals(c.sort_values("literal_name").reset_index(drop=True)):
    out["status"]="DUAL_PARSER_DISAGREEMENT";emit();sys.exit(0)
req(a.literal_name.is_unique and a.plant.is_unique,"unique source names")
a.to_csv(OUT/"crop_height_table_text_agreement.csv",index=False)
nw=pd.read_csv(io.BytesIO(member("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e","resource_source_ledger.csv")),dtype=str,keep_default_na=False)
nw=nw[nw.Interaction.eq("Frugivory")]
ow=pd.read_csv(io.BytesIO(member("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90","fruit_resource_ledger.csv")),dtype=str,keep_default_na=False)
ar=pd.read_csv(io.BytesIO(member("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90","all_reference_region_rows.csv")),dtype=str,keep_default_na=False)
ban=set(ar.loc[ar.country_region.str.startswith("malaysia")|ar.country_region.isin(["unknown","magagascar"]),"reference"])
def norm(v):return " ".join(str(v).strip().casefold().replace("_"," ").split())
def census(d,tag):
    q=d.copy();q["literal_plant_key"]=q.plant.map(norm)
    q["accepted_plant_key"]=q.accepted_name.map(norm)
    z=set(a.loc[a.strict_name,"plant"]);both=q.literal_plant_key.isin(z)&q.accepted_plant_key.isin(z)&q.literal_plant_key.ne(q.accepted_plant_key)
    q=q[~both].copy();q["match"]=q.literal_plant_key.where(q.literal_plant_key.isin(z),q.accepted_plant_key)
    m=q[q["match"].isin(z)].merge(a[a.strict_name],left_on="match",right_on="plant",suffixes=("_diet","_trait"),validate="many_to_one")
    m.to_csv(OUT/(tag+"_matched_crop_heights.csv"),index=False)
    b=m.groupby("bat")["match"].nunique()
    good=b[b>=3]
    genera={x.split()[0] for x in good.index}
    return {"rows":len(m),"plant_taxa":m["match"].nunique(),"bats":len(b),"pairs":len(m[["bat","match"]].drop_duplicates()),"bats_ge3_matched_plants":len(good),"genera_ge3":len(genera),"support_gate":len(good)>=10 and len(genera)>=5,"conflicting_literal_accepted":int(both.sum()),"plant_matches":sorted(set(m["match"])),"bat_coverage":b.to_dict()}
out.update(status="DUAL_TEXT_AGREEMENT_SOURCE_CENSUS_VISUAL_REVIEW_PENDING",strict_source_taxa=int(a.strict_name.sum()),placement_counts=a.placement.value_counts().to_dict(),crop_min=float(a.min_crop_m.min()),crop_max=float(a.max_crop_m.max()),new_world=census(nw,"new_world"),old_world=census(ow,"old_world"),old_world_excluding_malaysia=census(ow[~ow.reference.isin(ban)],"old_world_external"),excluded_reference_count=len(ban),limitation="Single Borneo measurement site; no realized feeding height, abundance or ecological effect. Long Island and diameter tables retained as raw text and images only.")
emit()
