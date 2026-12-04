#!/usr/bin/env python3
"""Documented deployment observation unit. All exported outputs are aggregate."""
import argparse, calendar, datetime as dt, io, json, math, re, sys, zipfile
from pathlib import Path
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pyproj import Transformer
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"gbif_event_community"))
import event_admission as a

KEYS={"3571d905":"Baixo_Sabor","a5c98799":"Baixo_Sabor","95cd8fc7":"Foz_Tua","b3ce45d1":"Foz_Tua","d6fdde74":"Soeholt_Storskov","ee4df7bb":"Sao_Tome_Principe"}
WINDOW={"d6fdde74":(dt.date(2020,6,24),dt.date(2020,7,14)), "ee4df7bb":(dt.date(2022,8,1),dt.date(2022,9,30))}
def prior(path,hash,member):
    b=path.read_bytes();a.need(a.sha(b)==hash,"prior archive hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        a.need(z.testzip() is None,"prior CRC")
        return json.loads(z.read(member))
def bounds(s):
    s=s.strip()
    m=re.fullmatch(r"(\d{4})(?:-(\d{2})(?:-(\d{2})(?:[T ]\d{2}:\d{2}(?::\d{2}(?:\.\d+)?)?(?:Z|[+-]\d{2}:?\d{2})?)?)?)?",s)
    if not m:return None
    y=int(m[1]);mo=int(m[2]) if m[2] else None;d=int(m[3]) if m[3] else None
    try:
        if d:lo=hi=dt.date(y,mo,d)
        elif mo:lo=dt.date(y,mo,1);hi=dt.date(y,mo,calendar.monthrange(y,mo)[1])
        else:lo=dt.date(y,1,1);hi=dt.date(y,12,31)
        return lo,hi
    except ValueError:return None
def interval(s):
    s=s.strip();q=re.split(r"\s*/\s*|\s+(?:-|–|to)\s+",s)
    if len(q)==1:return bounds(q[0])
    if len(q)!=2:return None
    if re.fullmatch(r"\d{2}",q[1]) and re.fullmatch(r"\d{4}-\d{2}-\d{2}",q[0]):q[1]=q[0][:8]+q[1]
    lo=bounds(q[0]);hi=bounds(q[1])
    return (lo[0],hi[1]) if lo and hi and lo[0]<=hi[1] else None
def quarter(d):return d.year,(d.month-1)//3+1
def duration(e,prefix):
    v=a.num(e["sampleSizeValue"]);u=a.norm(e["sampleSizeUnit"])
    if prefix not in WINDOW:
        if u in ("minute","minutes","min") and v in ((10.,15.) if prefix=="95cd8fc7" else (10.,) if prefix=="b3ce45d1" else (15.,)):
            return "active_point_"+str(int(v))+"_minutes","recorded_numeric"
        return None,None
    if prefix=="d6fdde74":
        if v is not None or u:return None,None
        # Documented fixed two-night deployment; effort text audited separately. Do not convert to hours.
        t=a.norm(e["samplingEffort"])
        if t and not re.search(r"(?:two|2)\s*(?:(?:consecutive|recording)\s*)?night",t):return None,None
        return "autonomous_two_full_nights","nominal_protocol"
    # Duration and duty cycle differ from continuous active minutes. Preserve field units.
    if v is None and not u:return "autonomous_48h_duty_cycled","nominal_protocol"
    if (u in ("day","days") and v==2) or (u in ("hour","hours","h") and v==48) or (u in ("minute","minutes","min") and v==480):
        return "autonomous_48h_duty_cycled","nominal_protocol_corroborated"
    return None,None
def audit(row,meta,refs):
    allnames,pos,fam,gen,eligible=refs
    prefix=row["key"].split("-")[0];program=KEYS[prefix]
    r={k:row.get(k) for k in ["key","title","doi","archive_sha256","meta_sha256"]};r.update(program=program,status="START")
    try:
        z,status,endpoint=a.load_archive(meta)
        a.need(z is not None,"archive download "+status)
        a.need(a.sha(z)==row["archive_sha256"],"prior raw digest mismatch")
        with zipfile.ZipFile(io.BytesIO(z)) as f:
            a.need(sum(x.file_size for x in f.infolist())<=400*1024**2 and f.testzip() is None,"archive CRC/size")
            es,os,mh=a.schema(f);a.need(mh==row["meta_sha256"],"meta replay")
            events={};ident=set()
            for e in a.read_rows(f,es,a.EVENT):
                a.need(e["_id"] and e["eventID"] and e["_id"] not in events and e["eventID"] not in ident,"event identity")
                events[e["_id"]]=e;ident.add(e["eventID"])
            a.need(len(events)==row["core_events"],"core count replay")
            r["core_events"]=len(events)
            # Metadata-only candidate selection occurs before reading occurrence extension.
            coords={(a.num(e["decimalLatitude"]),a.num(e["decimalLongitude"])) for e in events.values()}
            allow_event_site=prefix=="ee4df7bb" and len(events)==len(coords)==165 and all(None not in v for v in coords)
            r["documented_one_event_per_site"]=bool(allow_event_site)
            r["effort_field_values"]=[{"value":k[0],"unit":k[1],"effort_text":k[2],"count":v} for k,v in sorted(Counter((e["sampleSizeValue"],e["sampleSizeUnit"],e["samplingEffort"][:120]) for e in events.values()).items())[:30]]
            r["date_parse_census"]={}
            trans=Transformer.from_crs(4326,6933,always_xy=True)
            attr=Counter();sensitivity=Counter();groups=defaultdict(list);site_groups=defaultdict(set)
            for eid,e in events.items():
                days=interval(e["eventDate"])
                if days is None:
                    attr["date_unresolved"]+=1
                    if prefix not in WINDOW:continue
                    days=WINDOW[prefix];sensitivity["source_envelope_only"]+=1;scope="source_envelope"
                else:scope="primary";attr["date_parsed"]+=1
                if not a.START<=days[0]<=days[1]<=a.END:attr["outside_period"]+=1;continue
                if quarter(days[0])!=quarter(days[1]):
                    attr["cross_quarter"]+=1
                    if scope!="source_envelope":continue
                    y,q=days[0].year,0
                else:y,q=quarter(days[0])
                attr["period_metadata_events"]+=1
                la,lo=a.num(e["decimalLatitude"]),a.num(e["decimalLongitude"]);unc=a.num(e["coordinateUncertaintyInMeters"])
                if la is None or lo is None or not (-90<=la<=90 and -180<=lo<=180) or a.norm(e["geodeticDatum"]).replace(" ","") not in ("wgs84","epsg:4326","epsg4326","wgs1984"):
                    attr["coordinate_or_datum_stop"]+=1;continue
                if unc is None or not 0<=unc<=1000:attr["uncertainty_stop"]+=1;continue
                country=e["countryCode"] or e["country"];proto=a.norm(e["samplingProtocol"])
                loc=e["locationID"] or (e["eventID"] if allow_event_site else "")
                if not country or not proto or not loc:attr["location_protocol_country_stop"]+=1;continue
                dur,eff=duration(e,prefix)
                if dur is None:attr["effort_stop"]+=1;continue
                x,yxy=trans.transform(lo,la)
                by,bx=math.floor(yxy/12000),math.floor(x/12000)
                rowi=int(math.floor((7348382-yxy)/96514.95774647887));coli=int(math.floor((x+17367529)/96486.27222222222))
                cell=rowi*360+coli if 0<=rowi<142 and 0<=coli<360 else -1
                k=(scope,country,loc,y,q,proto,dur,eff)
                groups[k].append((days,a.sha(e["eventID"].encode()),eid,(by,bx),cell))
                site_groups[(scope,country,loc,y,q,proto,dur,eff)].add((by,bx))
                attr["metadata_eligible_events"]+=1
            selected={}
            for k,v in groups.items():
                if len(site_groups[k])!=1:attr["site_grid_inconsistent_strata"]+=1;continue
                x=min(v,key=lambda v:(v[0][0],v[0][1],v[1]));selected[x[2]]=(k,x)
            attr["selected_site_strata"]=len(selected)
            # Explicit status; never interpret a missing extension row as absence.
            d=defaultdict(lambda:{"present":set(),"absent":set(),"exact":set(),"unknown":False,"conflict":False,"count":0})
            counts=Counter();occids=set()
            for o in a.read_rows(f,os,a.NAMES):
                counts["occurrence_rows"]+=1
                a.need(o["_id"] in events,"orphan link")
                name=a.norm(o["scientificName"]);tokens=name.split();two=" ".join(tokens[:2]);g=a.norm(o["genus"])
                isbat=a.norm(o["order"])=="chiroptera" or a.norm(o["family"]) in fam or g in gen or (tokens and tokens[0] in gen) or two in allnames or name=="chiroptera"
                if not isbat:continue
                counts["bat_rows"]+=1
                if o["occurrenceID"]:
                    a.need(o["occurrenceID"] not in occids,"duplicate bat occurrenceID");occids.add(o["occurrenceID"])
                if o["_id"] not in selected:continue
                q=d[o["_id"]];status=a.norm(o["occurrenceStatus"]);n=a.num(o["individualCount"])
                label=name or g or a.norm(o["family"]) or "unresolved"
                exact=a.norm(o["taxonRank"])=="species" and two in pos and not re.search(r"[/+|]|\b(?:cf|aff|complex|group|or|and|sensu lato)\b",name)
                if g and (not tokens or g!=tokens[0]):exact=False
                if o["specificEpithet"] and (len(tokens)<2 or a.norm(o["specificEpithet"])!=tokens[1]):exact=False
                label=two if exact else label
                if status not in ("present","absent"):q["unknown"]=True;continue
                if (status=="present" and n is not None and n<=0) or (status=="absent" and n is not None and n>0):q["conflict"]=True
                q[status].add(label);q["count"]+=1
                if status=="present" and exact:q["exact"].add(two)
            a.need(counts["occurrence_rows"]==row["occurrence_census"]["occurrence_rows"] and counts["bat_rows"]==row["occurrence_census"]["bat_candidate_rows"],"original occurrence count replay")
            by=defaultdict(list);distinct=defaultdict(set);allsp=defaultdict(set);support=Counter()
            for eid,(k,x) in selected.items():
                scope,country,loc,year,qtr,proto,dur,eff=k
                q=d.get(eid)
                if not q or not q["count"]:support[scope+"_no_explicit_bat_record"]+=1;continue
                if q["unknown"] or q["conflict"] or q["present"]&q["absent"]:support[scope+"_status_stop"]+=1;continue
                support[scope+"_explicit_status_selected"]+=1
                if not q["present"]:support[scope+"_explicit_zero_selected"]+=1
                if len(q["exact"])<3:support[scope+"_lt3_mapped_species"]+=1;continue
                if len(q["exact"])/len(q["present"])<.8:support[scope+"_lt80pct_mapped"]+=1;continue
                support[scope+"_eligible_site_strata"]+=1
                distinct[scope].add((country,loc));allsp[scope].update(q["exact"])
                by[(scope,country,year,qtr,proto,dur,eff)].append((loc,x[3],x[4],q["exact"]))
            summaries=[]
            for k,v in sorted(by.items()):
                scope,country,year,qtr,proto,dur,eff=k
                good=[x for x in v if x[2] in eligible]
                sites=len({x[0] for x in v});b12=len({x[1] for x in v})
                coarse=len({x[2] for x in good})
                summaries.append({"scope":scope,"country":country,"year":year,"quarter":qtr,"protocol":proto,"duration":dur,"effort_basis":eff,"sites":sites,"blocks12":b12,
                    "coarse_matched_sites":len({x[0] for x in good}),"coarse_cells":coarse,"mapped_species":len(set().union(*(x[3] for x in v))),
                    "native_candidate":bool(sites>=5 and b12>=3),"coarse_candidate":bool(len({x[0] for x in good})>=5 and len({x[1] for x in good})>=3 and coarse>=2)})
            r.update(status="AUDITED",metadata_attrition=dict(attr),sensitivity=dict(sensitivity),selection_attrition=dict(support),
              occurrence_replay=dict(counts),unique_eligible_sites_by_scope={k:len(v) for k,v in distinct.items()},mapped_species_by_scope={k:len(v) for k,v in allsp.items()},
              summaries=summaries,primary_native_strata=sum(x["native_candidate"] and x["scope"]=="primary" for x in summaries),
              primary_coarse_strata=sum(x["coarse_candidate"] and x["scope"]=="primary" for x in summaries))
    except Exception as e:
        r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):r["reason"]=str(e)[:160]
    return r
def main():
    p=argparse.ArgumentParser()
    for k in ("prior","metadata","environment","out"):p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    old=prior(args.prior,"28cedd51f75ee47bc0cf228f9cf127767c5c69a0d9b8dccd8d0302e6147e6606","admission.json")
    dis=prior(args.prior,"28cedd51f75ee47bc0cf228f9cf127767c5c69a0d9b8dccd8d0302e6147e6606","discovery.json")
    rows=[r for r in old["rows"] if r["key"].split("-")[0] in KEYS]
    a.need(len(rows)==6 and all(r["status"]=="AUDITED" for r in rows),"source roster")
    meta={r["key"]:r for r in dis["rows"]}
    refs=a.source_meta(args)
    out=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for r in pool.map(lambda r:audit(r,meta[r["key"]],refs),rows):
            out.append(r);print("DEPLOYMENT_SOURCE "+json.dumps({k:r.get(k) for k in ["program","key","status","reason","metadata_attrition","selection_attrition","primary_native_strata","primary_coarse_strata"]}),flush=True)
    native={r["program"] for r in out if r.get("primary_native_strata",0)>0}
    coarse={r["program"] for r in out if r.get("primary_coarse_strata",0)>0}
    countries={s["country"] for r in out for s in r.get("summaries",[]) if s["scope"]=="primary" and s["native_candidate"]}
    result={"status":"COMPLETE","sources":out,"native_programs":sorted(native),"coarse_programs":sorted(coarse),"native_countries":sorted(countries),
      "broad_admit":bool(len(native)>=5 and len(countries)>=3),"note":"Nominal effort, not measured uptime. Separate duration/protocol; repeated sites across releases/quarters not independent."}
    a.write(result,args.out/"deployment_result.json");print("DEPLOYMENT_RESULT "+json.dumps(result,allow_nan=False,default=str,separators=(",",":")),flush=True)
if __name__=="__main__":main()
