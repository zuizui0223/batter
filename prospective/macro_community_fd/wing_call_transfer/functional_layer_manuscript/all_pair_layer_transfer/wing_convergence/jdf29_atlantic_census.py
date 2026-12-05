"""Full Atlantic_BATS campaign strata census; source-exact Panama and Yoh readback."""
import csv,io,json,urllib.request,hashlib,zipfile,collections,re,math,datetime
from pathlib import Path
from openpyxl import load_workbook
from concurrent.futures import ThreadPoolExecutor
OUT=Path("jdf29_atlantic_census");OUT.mkdir(exist_ok=True)
HERE=Path(__file__).resolve().parent
roster={r["species"] for r in json.loads((HERE/"JDF29_INPUT_20261205.json").read_text())["traits"]}
sha=lambda b:hashlib.sha256(b).hexdigest()
norm=lambda s:"_".join(str(s).strip().casefold().split())
def get(url,cap):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public-data verification","Accept":"*/*"}),timeout=70) as f:
        b=f.read(cap+1);assert len(b)<=cap
    return b
def read_archive(vid,files,cap):
    b=get("https://datadryad.org/api/v2/versions/"+str(vid)+"/download",cap)
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(x.file_size for x in z.infolist())<=100*1024**2 and z.testzip() is None
        for name,digest in files.items():
            m=[n for n in z.namelist() if Path(n).name==name];assert len(m)==1
            x=z.read(m[0]);assert sha(x)==digest
            out[name]=x
    return out,sha(b)
def excel(raw,sheet):
    wb=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    return [r for r in wb[sheet].values if any(x is not None and str(x).strip() for x in r)]
def table(raw):
    try:
        t=raw.decode("utf-8-sig")
        enc="utf-8-sig" if raw.startswith(b"\xef\xbb\xbf") else "utf-8"
    except UnicodeDecodeError:
        t=raw.decode("cp1252",errors="strict")
        enc="cp1252"
    assert t.encode(enc)==raw
    a=list(csv.reader(io.StringIO(t)))
    if len(a[0])==1 and "," in a[0][0]:
        assert all(len(x)==1 for x in a)
        a=[next(csv.reader([x[0]])) for x in a]
    assert all(len(x)==len(a[0]) for x in a)
    return [dict(zip(a[0],x)) for x in a[1:]],a[0]
def atlantic():
    base="https://raw.githubusercontent.com/LEEClab/Atlantic_series/136aa78f49e14a4160b40b4456f21b7677c625c4/ATLANTIC_BATS/DATASET/2018_02_d21/"
    pins={"ATLANTIC_BATS_Capture.csv":"ef1af2d4f2a3ead54bdef403c05eca6bd5fdb6b8","ATLANTIC_BATS_Reference.csv":"cee57b2287a1aabe8241f0c671de5ea76bd88524","ATLANTIC_BATS_Study_site.csv":"b16f12a538ba92b8455905ab16a7a72f3f19a528"}
    rows={}; encodings={}
    for f,h in pins.items():
        b=get(base+f,10*1024**2)
        assert hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()==h
        try:
            b.decode("utf-8-sig"); encodings[f]="utf-8-sig" if b.startswith(b"\xef\xbb\xbf") else "utf-8"
        except UnicodeDecodeError:
            encodings[f]="cp1252 (strict reversible)"
        rows[f]=table(b)[0]
    a,ref,site=[rows[f] for f in pins]
    assert all(k in a[0] for k in ["ID","Strata_sampling","Species","Capture_number","Year_start","Year_finish","Method","Community"])
    def strata(x):return str(x).strip()
    def num(x):
        try:
            z=float(x)
            return z if math.isfinite(z) and z>=0 else None
        except:return None
    def counts(rr):
        v=[num(r["Capture_number"]) for r in rr]
        return {"rows":len(rr),"sites":len({r["ID"] for r in rr}),"capture_sum":sum(x for x in v if x is not None),"zero_rows":sum(x==0 for x in v),"missing_or_invalid_count_rows":sum(x is None for x in v),"positive_species":len({r["Species"] for r,x in zip(rr,v) if x is not None and x>0})}
    G=collections.defaultdict(list)
    # Exact campaign key includes dates, duration, season, method and community, no guessed merges.
    campaign=["ID","Year_start","Year_finish","Duration","Season","Method","Community"]
    for r in a:G[tuple(r[k] for k in campaign)].append(r)
    S=collections.defaultdict(list)
    for r in a:S[strata(r["Strata_sampling"])].append(r)
    combos=collections.Counter("|".join(sorted({strata(r["Strata_sampling"]) for r in g})) for g in G.values())
    refs=collections.defaultdict(list);sites=collections.defaultdict(list)
    for r in ref:refs[r["ID"]].append(r)
    for r in site:sites[r["ID"]].append(r)
    # All multi-label sites/campaigns exposed; no ecological use of opaque strata codes.
    candidates=[]
    for key,g in G.items():
        labels=sorted({strata(r["Strata_sampling"]) for r in g})
        if len(labels)>1:
            candidates.append({"campaign":dict(zip(campaign,key)),"strata":{v:counts([r for r in g if strata(r["Strata_sampling"])==v]) for v in labels}})
    site_labels=collections.defaultdict(set)
    for r in a:site_labels[r["ID"]].add(strata(r["Strata_sampling"]))
    upper=[]
    for id,lab in sorted(site_labels.items()):
        # Conservatively report every label other than exact U, blank or NA, not claiming upper height.
        if not any(x.casefold() not in ("u","","na","n/a","unknown") for x in lab):continue
        upper.append({"site":id,"labels":sorted(lab),"counts":counts([r for r in a if r["ID"]==id]),"references":[{"type":r["Type"],"reference":r["References"]} for r in refs[id]],"site_key_rows":len(sites[id])})
    duplicate=collections.Counter(tuple(r[k] for k in campaign+["Strata_sampling","Species"]) for r in a)
    return {"source_blobs":pins,"encodings":encodings,"schema":list(a[0]),"reference_columns":list(ref[0]),"site_columns":list(site[0]),"all":counts(a),"campaign_fields":campaign,"campaigns":len(G),"strata":{k:counts(v) for k,v in sorted(S.items())},"campaign_strata_combinations":dict(combos),"multi_strata_campaigns":candidates,"multi_label_site_count":sum(len(v)>1 for v in site_labels.values()),"duplicate_campaign_strata_species_keys":sum(v>1 for v in duplicate.values()),"unmatched_capture_site_ids":sorted(set(site_labels)-set(sites)),"unmatched_capture_reference_ids":sorted(set(site_labels)-set(refs)),"non_U_candidate_sites":upper}
def panama():
    f="Bat capture data_Panama&Brazil.xlsx"
    data,h=read_archive(29669,{f:"cedbffc32950d7a5473efe02eb7327c64664644613bbdc16be2f9bd1432d4368"},10*1024**2)
    b=data[f];out={"archive_sha256":h,"member_sha256":sha(b)}
    for label,sheet,cs,mi,ci,header in [("Panama","Capture data_Panama","Abbreviations_Panama",1,2,False),("BDFFP","Capture data_BDFFP","Species codes_BDFFP",0,1,True)]:
        a=excel(b,sheet);rr=[dict(zip(a[0],x)) for x in a[1:]]
        cc=excel(b,cs)
        if header:cc=cc[1:]
        mapping=collections.defaultdict(set)
        for x in cc:
            if len(x)>max(mi,ci) and x[mi] is not None and x[ci] is not None:
                mapping[str(x[mi]).strip().casefold()].add(norm(x[ci]))
        key="Species" if label=="Panama" else "Code"
        co=collections.Counter(str(r[key]).strip().casefold() for r in rr)
        matched={k:next(iter(v)) for k,v in mapping.items() if len(v)==1}
        mc=collections.Counter()
        for k,n in co.items():
            if matched.get(k) in roster:mc[matched[k]]+=n
        dt=[str(r["Date"])[:10] for r in rr if isinstance(r["Date"],(datetime.date,datetime.datetime))]
        out[label]={"rows":len(rr),"net_type_counts":dict(collections.Counter(str(r["Net type"]) for r in rr)),"code_count":len(co),"mapping_conflicts":{k:sorted(v) for k,v in mapping.items() if len(v)>1},"unmatched_codes":{k:n for k,n in co.items() if k not in matched},"exact_JDF29_species_counts":dict(mc),"native_datetime_rows":len(dt),"native_datetime_range":[min(dt),max(dt)] if dt else None,"unique_sites":len({r["Site"] for r in rr}),"unique_site2":len({r.get("Site2") for r in rr}) if label=="BDFFP" else None,"date_site_key_count":len({(str(r["Date"]),r.get("Site2") if label=="BDFFP" else r["Site"]) for r in rr})}
    return out
def yoh():
    files={"Auto_UC_species_clean.csv":"cd4dd59e8e6ad93ed60bcd2c568f997cd97b7872846f1377bdd47f84749900c7","Auto_UC_orginial.csv":"ee4e5f78392e936ae1120832dd45040a60c7cec031e39db0d623e8dcff3dbe1e"}
    data,h=read_archive(286547,files,65*1024**2)
    c,_=table(data["Auto_UC_species_clean.csv"]);r,_=table(data["Auto_UC_orginial.csv"])
    fields=["Season","Location","Transect","Distance","Habitat","Species"]
    def k(x):return tuple(str(x[z]).strip() for z in fields)
    raw=collections.Counter(k(x) for x in r)
    clean=collections.Counter();nkey=collections.Counter()
    for x in c:
        key=k(x);nkey[key]+=1
        v=float(x["No."]);assert v>=0 and v.is_integer()
        clean[key]+=int(v)
    rawonly=set(raw)-set(clean);cleanonly=set(clean)-set(raw);common=set(raw)&set(clean)
    mismatch={a:raw[a]-clean[a] for a in common if raw[a]!=clean[a]}
    codes=collections.defaultdict(set);points=collections.defaultdict(set)
    for x in r:
        point=k(x)[:4];codes[x["Code"]].add(point);points[point].add(x["Code"])
    # Observe token shape without assuming it is date/time or filling missing nights.
    patterns=collections.Counter()
    fn=collections.Counter(x["Filename"] for x in r)
    for x in r:
        s=x["Filename"]
        patterns["8digit_token"]+=bool(re.search(r"(?<!\d)\d{8}(?!\d)",s))
        patterns["14digit_token"]+=bool(re.search(r"(?<!\d)\d{14}(?!\d)",s))
        patterns["YYYYMMDD_HHMMSS"]+=bool(re.search(r"(?<!\d)20\d{6}[_-]\d{6}(?!\d)",s))
    def coverage(tab):
        hh=collections.defaultdict(set);sp=collections.defaultdict(set)
        for a,n in tab.items():
            if n>0:
                hh[a[:4]].add(a[4]);sp[a[:4]].add(a[5])
        pairs=[a for a,v in hh.items() if {"C","U"}<=v]
        return {"positive_station_season_contexts":len(hh),"both_layer_contexts":len(pairs),"nominal_station_keys":len({x[1:] for x in hh}),"at_least_5_sonotypes_and_both_layers":sum(len(sp[a])>=5 for a in pairs)}
    return {"archive_sha256":h,"member_sha256":files,"raw_rows":len(r),"clean_rows":len(c),"raw_sum":sum(raw.values()),"clean_sum":sum(clean.values()),"raw_keys":len(raw),"clean_keys":len(clean),"common_keys":len(common),"raw_only_keys":len(rawonly),"raw_only_passes":sum(raw[a] for a in rawonly),"clean_only_keys":len(cleanonly),"clean_only_passes":sum(clean[a] for a in cleanonly),"common_count_mismatch_keys":len(mismatch),"common_absolute_count_difference":sum(abs(v) for v in mismatch.values()),"clean_duplicate_keys":sum(v>1 for v in nkey.values()),"raw_unique_filenames":len(fn),"raw_repeated_filename_rows":len(r)-len(fn),"raw_filename_token_counts":dict(patterns),"unique_codes":len(codes),"codes_mapping_to_multiple_point_seasons":sum(len(v)>1 for v in codes.values()),"points_with_multiple_codes":sum(len(v)>1 for v in points.values()),"raw_support":coverage(raw),"clean_support":coverage(clean)}
def guard(fun):
    try:return {"status":"COMPLETE","result":fun()}
    except Exception as e:return {"status":"STOP","error":type(e).__name__+": "+str(e)[:300]}
if __import__("sys").argv[1:]==["--atlantic-only"]:
    o={"atlantic":guard(atlantic),"ecological_fit":False}
else:
    with ThreadPoolExecutor(max_workers=3) as pool:
        a,b,c=pool.map(guard,[atlantic,panama,yoh])
    o={"atlantic":a,"panama_brazil":b,"yoh":c,"ecological_fit":False}
(OUT/"receipt.json").write_text(json.dumps(o,indent=2,ensure_ascii=False,default=str))
print("JDF29_ATLANTIC_CENSUS_RESULT",json.dumps(o,ensure_ascii=False,default=str),flush=True)
