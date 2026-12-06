"""FG9 exact workbook overlap and phenology metadata inventory screen."""
import csv,io,zipfile,hashlib,json,sys,collections,math,re
from pathlib import Path
src,fg8,out=map(Path,sys.argv[1:4]);out.mkdir(parents=True,exist_ok=True)
def arc(p,h):
    b=p.read_bytes();assert hashlib.sha256(b).hexdigest()==h
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;return z
def mem(z,n):
    a=[x for x in z.namelist() if Path(x).name==n];assert len(a)==1;return z.read(a[0])
def norm(x):return " ".join(str(x).casefold().strip().replace("_"," ").split())
A=arc(src,"ea1e2fc98c2816adb531e712939a8f6afa770cdf9679c74acf5041f808ac95b6")
B=arc(fg8,"8a5ab30ccb1d7dcf1997dc82a4489cc2fcdeba1e21b56e3abffeb2f9fa070976")
F=arc(Path(__file__).with_name("fg6_frozen_inputs.zip"),"f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e")
def dic(z,n):return list(csv.DictReader(io.StringIO(mem(z,n).decode("utf-8-sig"))))
def rows(z,n):return list(csv.reader(io.StringIO(mem(z,n).decode("utf-8-sig"))))
P=dic(B,"plant_trait_ledger.csv");assert len(P)==170
names={norm(r["taxon_name"]):r["id"] for r in P};assert len(names)==170
foods=[r for r in dic(F,"external_food_sets.csv") if r["arm"]=="expanded7" and r["frame"]=="broad" and r["level2"]=="84"]
assert len(set(r["bat"] for r in foods))==7
cacti=["Melocactus zehntneri","Tacinga inamoena","Xiquexique gounellei","Pilosocereus pachycladus","Cereus jamacaru"]
ph=rows(A,"paixao_sheet_1.csv");assert [r[0] for r in ph[2:7]]==cacti
ef=rows(A,"paixao_sheet_2.csv");assert [r[0] for r in ef[1:6]]==cacti
mg=rows(A,"paixao_sheet_4.csv");assert mg[0]==["plant_sp.","height(m)","animal_class","number_visits"]
gmap={"melocactus":cacti[0],"xiquexique":cacti[2],"pilosocereus":cacti[3],"cereus":cacti[4]}
events=[]
for r in mg[1:]:
    if not any(r):continue
    if len(r)!=4 or norm(r[0]) not in gmap or norm(r[2]) not in {"bird","mammal","reptile"}:
        continue
    try:h=float(r[1].replace(",","."));n=float(r[3])
    except ValueError:continue
    assert math.isfinite(h) and h>=0 and n>=0
    events.append((gmap[norm(r[0])],h,norm(r[2]),n))
with (out/"cactus_height_records.csv").open("w",newline="") as f:
    w=csv.writer(f);w.writerow(["species","fruit_height_m","animal_class","visits","height_method","food_id"])
    for s,h,c,n in events:w.writerow([s,h,c,n,"literature mean" if s==cacti[0] else "visual field estimate",names.get(norm(s),"")])
def groupstats(sp):
    v=[r for r in events if r[0]==sp];h=[r[1] for r in v]
    return {"plant":sp,"exact_food_id":names.get(norm(sp)),"external_held84_bats":sorted({r["bat"] for r in foods if r["accepted_id"]==names.get(norm(sp))}),"height_rows":len(v),"distinct_height_values":len(set(h)),"min_height":min(h) if h else None,"max_height":max(h) if h else None,"positive_visits":sum(r[3] for r in v)}
M=rows(A,"paixao_sheet_3.csv");batcol=M[0].index("Bat")
batrecs=[{"plant_code":r[0],"unidentified_bat_count":r[batcol]} for r in M[1:5]]
# All source inventory rows and conservative *candidate* screen fixed from metadata.
txt=mem(A,"mendoza.tsv").decode("utf-8-sig").splitlines();i=next(i for i,x in enumerate(txt) if x.startswith("ID\t"))
inv=list(csv.DictReader(txt[i:],delimiter="\t"));assert len(inv)==218
cols=list(inv[0]);obs=next(c for c in cols if c.startswith("Obs (DO"));mark=next(c for c in cols if c.startswith("Code (marked"));litter=next(c for c in cols if c.startswith("Code (LT"));species=next(c for c in cols if c.startswith("Spec No"));dur=next(c for c in cols if c.startswith("Duration"))
def yes(x):return norm(x)=="yes"
def num(x):
    try:return float(x)
    except:return math.nan
# Direct observation AND trees AND shrubs (not presumed strata) AND at least 12 months.
# Rank metadata only. Separate narrower marked individuals and no trap support.
cand=[]
for r in inv:
    if yes(r[obs]) and yes(r["Trees"]) and yes(r["Shrubs"]) and num(r[dur])>=12:
        cand.append({**r,"direct_marked":norm(r[mark])=="marked","not_litter_trap":norm(r[litter])=="no","species_ge30":num(r[species])>=30})
cand.sort(key=lambda r:(not(r["direct_marked"] and r["not_litter_trap"]),not r["species_ge30"],-num(r[dur]),r["ID"]))
with (out/"phenology_candidate_queue.csv").open("w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=list(cand[0]) if cand else cols);w.writeheader();w.writerows(cand)
report={"source_zip_sha256":hashlib.sha256(src.read_bytes()).hexdigest(),"cactus_plant_matches":[groupstats(s) for s in cacti],"height_rows":len(events),"workbook_unclassified_bat_counts":batrecs,"identified_focal_bats":0,"available_standing_fruit_height_records":0,"phenology_inventory":{"n":len(inv),"countries":dict(collections.Counter(r["Country"] for r in inv)),"direct_observation":sum(yes(r[obs]) for r in inv),"direct_tree_and_shrub_12month_candidates":len(cand),"candidate_countries":dict(collections.Counter(r["Country"] for r in cand)),"marked_no_litter":sum(r["direct_marked"] and r["not_litter_trap"] for r in cand),"marked_no_litter_ge30_species":sum(r["direct_marked"] and r["not_litter_trap"] and r["species_ge30"] for r in cand),"candidate_head":[{k:r[k] for k in ["ID","Reference","Area","Country",species,dur,"URL ref"]} for r in cand[:20]],"warning":"Metadata screening only; no confirmed fruit height measurement or open raw data from queue."},"direct_macro_gate":"STOP_NO_ELIGIBLE_REGION","no_ecological_fit":True}
(out/"audit.json").write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n")
print("FG9_AUDIT",json.dumps(report,ensure_ascii=False),flush=True)
