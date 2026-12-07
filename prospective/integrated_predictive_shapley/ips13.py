"""IPS13: seasonal shifts in recorded canopy/understory allocation.
Frozen support and held-block predictions, no ecological SDM fitting."""
import csv,io,json,hashlib,zipfile,urllib.request,pathlib,math,statistics,itertools,collections
from decimal import Decimal
OUT=pathlib.Path("ips13_output");OUT.mkdir(exist_ok=True)
SRC=pathlib.Path("ips13_inputs")
PINS={"greensboro.csv":"3d683af10ae4e57bd957f4243d946be090d92121","amana.csv":"74da551f6049b1b0a23b7ad8c1eaab34793f65ee","amana_supply.csv":"ca30470baa7322ab3a821461585411ff96a39b70"}
NAMED={"CB":"Cormura brevirostris","EB":"Eptesicus brasiliensis","FH":"Furipterus horrens","PK":"Peropteryx kappleri","PM":"Peropteryx macrotis","MRN":"Myotis riparius","PP":"Pteronotus personatus","SB":"Saccopteryx bilineata","SL":"Saccopteryx leptura","RN":"Rhynchonycteris naso","PG":"Pteronotus gymnonotus","P5":"Pteronotus alitonus"}
TARGET={"artibeus_concolor","artibeus_lituratus","artibeus_obscurus","artibeus_planirostris","carollia_brevicauda","carollia_perspicillata","chiroderma_villosum","glossophaga_soricina","rhinophylla_pumilio"}
audit=collections.Counter()
def mean(a):return statistics.fmean(a)
def group(a,key):
    d=collections.defaultdict(list)
    for r in a:d[key(r)].append(r)
    return d
def readcsv(b):return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
def pin(f):
    b=(SRC/f).read_bytes()
    assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==PINS[f],f
    return readcsv(b)
def integer(x):
    d=Decimal(str(x));assert d==int(d) and d>=0
    return int(d)
def row(block,location,s,dlo,dhi,wlo,whi,de=1.,we=1.):
    assert min(dlo,dhi,wlo,whi)>=0 and de>0 and we>0
    y0=math.log((dhi+.5)/(dlo+.5)/de);y1=math.log((whi+.5)/(wlo+.5)/we)
    return {"block":block,"location":location,"label":s,"before_low":dlo,"before_high":dhi,"after_low":wlo,"after_high":whi,"before_effort_ratio":de,"after_effort_ratio":we,"before_y":y0,"after_y":y1,"delta":y1-y0}
def sign(x):return 0 if abs(x)<=1e-12 else (1 if x>0 else -1)
def agree(x,y):return .5 if sign(x)==0 or sign(y)==0 else float(sign(x)==sign(y))
def descriptive(rows):
    if not rows:return None
    d=[r["delta"] for r in rows];m=mean(d);var=mean((v-m)**2 for v in d);m2=mean(v*v for v in d)
    assert abs(m2-m*m-var)<1e-10;audit["moment_identity"]+=1
    pairs=list(itertools.combinations(rows,2))
    rank=mean(agree(a["before_y"]-b["before_y"],a["after_y"]-b["after_y"]) for a,b in pairs) if pairs else None
    return {"n":len(rows),"mean_before":mean(r["before_y"] for r in rows),"mean_after":mean(r["after_y"] for r in rows),"mean_delta":m,"sd_delta":math.sqrt(var),"delta_mse":m2,"common_fraction":m*m/m2 if m2 else None,"up":sum(sign(x)>0 for x in d),"down":sum(sign(x)<0 for x in d),"ties":sum(sign(x)==0 for x in d),"pair_n":len(pairs),"rank_agreement":rank,"opposite_pairs":sum(sign(a["before_y"]-b["before_y"])*sign(a["after_y"]-b["after_y"])==-1 for a,b in pairs)}
def forecast(rows,mode):
    by=group(rows,lambda r:r["block"]);pred=[];skips=[]
    for b,t in sorted(by.items()):
        l=t[0]["location"]
        tr=[r for r in rows if (r["block"]!=b if mode=="block" else r["location"]!=l)]
        labs=set(r["label"] for r in tr)
        ts=[r for r in t if r["label"] in labs]
        if len(ts)<3:
            skips.append({"block":b,"eligible":len(t),"matched":len(ts)});continue
        sl={r["label"] for r in ts}
        donor=[r for r in tr if r["label"] in sl]
        dm=group(donor,lambda r:r["block"]);g=mean(mean(r["delta"] for r in a) for a in dm.values())
        for r in ts:
            ds=[x["delta"] for x in donor if x["label"]==r["label"]]
            assert ds
            pred.append({**r,"donors":len(ds),"Z":0.,"G":g,"S":mean(ds)})
    def summary(a):
        if not a:return None
        egroup=group(a,lambda r:r["block"]);out={}
        for k in ["Z","G","S"]:
            scores=[]
            for b,rs in egroup.items():
                e=[r["delta"]-r[k] for r in rs];cm=mean(e);mse=mean(x*x for x in e);center=mean((x-cm)**2 for x in e)
                assert abs(mse-cm*cm-center)<1e-10;audit["forecast_identity"]+=1
                pair=mean(agree(a["delta"]-b["delta"],a[k]-b[k]) for a,b in itertools.combinations(rs,2))
                scores.append({"block":b,"location":rs[0]["location"],"n":len(rs),"mse":mse,"mae":mean(abs(x) for x in e),"common":cm*cm,"center":center,"delta_sign":mean(agree(r["delta"],r[k]) for r in rs),"delta_rank":pair})
            out[k]={**{k2:mean(r[k2] for r in scores) for k2 in ["mse","mae","common","center","delta_sign","delta_rank"]},"by_block":scores}
        out["S_vs_G"]={m:out["G"][m]-out["S"][m] for m in ["mse","mae","common","center"]}
        out["S_vs_Z"]={m:out["Z"][m]-out["S"][m] for m in ["mse","mae","common","center"]}
        out["G_vs_Z"]={m:out["Z"][m]-out["G"][m] for m in ["mse","mae","common","center"]}
        out["S_vs_G_positive_blocks"]=sum(a["mse"]>b["mse"] for a,b in zip(out["G"]["by_block"],out["S"]["by_block"]))
        return out
    return {"mode":mode,"test_rows":len(pred),"eligible_rows":len(rows),"blocks":len(set(r["block"] for r in pred)),"locations":len(set(r["location"] for r in pred)),"skips":skips,"scores":summary(pred),"by_location":{k:summary(v) for k,v in group(pred,lambda r:r["location"]).items()},"omit_block":{b:summary([r for r in pred if r["block"]!=b]) for b in sorted(set(r["block"] for r in pred))},"predictions":pred}
def panel(rows,cut,modes):
    admitted=[r for r in rows if r["before_low"]+r["before_high"]>=cut and r["after_low"]+r["after_high"]>=cut]
    by=group(admitted,lambda r:r["block"])
    return {"cutoff":cut,"rows":len(admitted),"labels":len(set(r["label"] for r in admitted)),"blocks":len(by),"descriptive":{b:descriptive(a) for b,a in sorted(by.items())},"by_label":{s:{"n":len(a),"mean_delta":mean(r["delta"] for r in a),"positive":sum(sign(r["delta"])>0 for r in a),"negative":sum(sign(r["delta"])<0 for r in a),"delta_range":[min(r["delta"] for r in a),max(r["delta"] for r in a)]} for s,a in sorted(group(admitted,lambda r:r["label"]).items())},"forecasts":{m:forecast(admitted,m) for m in modes},"observed":admitted}
def amana():
    a=pin("amana.csv");supply=pin("amana_supply.csv")
    a=[r for r in a if r["habitat"]=="tf" and r["season"] in ["wet","dry"] and "sp." not in r["species"]]
    g=group(a,lambda r:r["species"]);rr=[]
    for s,b in sorted(g.items()):
        assert len(b)==2 and {r["season"] for r in b}=={"wet","dry"}
        x={r["season"]:r for r in b};d=x["dry"];w=x["wet"]
        rr.append(row("Amana_tf","Amana",s,integer(d["low"]),integer(d["high"]),integer(w["low"]),integer(w["high"]),float(d["effort_ratio"]),float(w["effort_ratio"])))
    return {"source":"Amana terra firme same-season source table","nominal_effort_ratio":.3,"supply_table":supply,"scenarios":{f"{n}|{cut}":panel([r for r in rr if n=="all" or r["label"] in TARGET],cut,[]) for n in ["all","IPS9"] for cut in [5,10,25]}}
def greensboro():
    a=pin("greensboro.csv");g=group(a,lambda r:(r["year"],r["season"]));labels=list(a[0].keys())[8:]
    assert labels==["eptesicus_fuscus","lasiurus_borealis","lasiurus_cinereus","lasionycteris_noctivagans","nycticeius_humeralis","perimyotis_subflavus","tadarida_brasiliensis"],labels
    for k,v in g.items():
        assert len(v)==3 and {r["site"] for r in v}=={"roof","wild","woods"} and len({r["hours"] for r in v})==1
        assert len({r["nights"] for r in v})==1
        for r in v:assert sum(integer(r[s]) for s in labels)==integer(r["id_raw"])
    assert sum(integer(r["id_raw"]) for r in a)==50306
    def rows(first,second,upper):
        out=[]
        for y in sorted(set(r["year"] for r in a)):
            if (y,first) not in g or (y,second) not in g:continue
            x={r["site"]:r for r in g[y,first]};z={r["site"]:r for r in g[y,second]}
            for s in labels:
                out.append(row(y,y,s,integer(x["woods"][s]),integer(x[upper][s]),integer(z["woods"][s]),integer(z[upper][s])))
        return out
    return {"source":"Greensboro matched nights","nights":sum(integer(v[0]["nights"]) for v in g.values()),"identified_passes":sum(integer(r["id_raw"]) for r in a),"scenarios":{f"{first}->{second}|{u}|{cut}":panel(rows(first,second,u),cut,["block"]) for first,second in [("Summer","Fall"),("Spring","Summer"),("Summer","Winter")] for u in ["wild","roof"] for cut in [5,10,25]}}
def yoh():
    url="https://datadryad.org/api/v2/versions/286547/download"
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public-data provenance audit"}),timeout=90) as r:b=r.read(65*1024**2+1)
    assert len(b)<=65*1024**2
    archive=hashlib.sha256(b).hexdigest()
    expected={"Auto_UC_species_clean.csv":"cd4dd59e8e6ad93ed60bcd2c568f997cd97b7872846f1377bdd47f84749900c7","Auto_UC_orginial.csv":"ee4e5f78392e936ae1120832dd45040a60c7cec031e39db0d623e8dcff3dbe1e","README.txt":"b4676856470564efacb54b0a0ff794f95f08e6ea942ae0f339847a80e65ed21f","README.md":"2fed5276a952f0147a396734a2772abdf787c14145238fc5ca972599daaf7855"}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        members={pathlib.Path(x.filename).name:z.read(x) for x in z.infolist() if not x.is_dir()}
        assert set(members)==set(expected)
        assert all(hashlib.sha256(members[n]).hexdigest()==v for n,v in expected.items())
    a=readcsv(members["Auto_UC_species_clean.csv"])
    def key(r):
        return (r["Location"].strip(),r["Transect"].strip(),str(Decimal(r["Distance"]).normalize()),r["Season"].strip(),r["Habitat"].strip(),r["Species"].strip())
    clean=collections.Counter()
    for r in a:clean[key(r)]+=integer(r["No."])
    raw=collections.Counter()
    nraw=0
    for r in csv.DictReader(io.StringIO(members["Auto_UC_orginial.csv"].decode("utf-8-sig"))):
        raw[key(r)]+=1;nraw+=1
    assert len(a)==2664 and nraw==287699
    diff={k:(clean.get(k,0),raw.get(k,0)) for k in set(clean)|set(raw) if clean.get(k,0)!=raw.get(k,0)}
    rec={"archive_sha256":archive,"archive_same_as_prior":archive=="eb0aeeec1af5aa6d2b52ae381a5a80d6dced86967e861b51e00a9af876ab5047","all_member_hashes_match":True,"clean_rows":len(a),"raw_rows":nraw,"clean_positive_passes":sum(clean.values()),"clean_group_keys":len(clean),"raw_group_keys":len(raw),"different_group_keys":len(diff),"difference_examples":[[list(k),list(v)] for k,v in sorted(diff.items())[:10]]}
    if diff:return {"status":"source_group_reconciliation_stop","source_audit":rec}
    assert len(clean)==len(a)
    assert {k[3] for k in clean}=={"Edge1","Edge2"} and {k[4] for k in clean}=={"C","U"}
    labels=sorted({k[5] for k in clean})
    assert set(NAMED)<=set(labels)
    ctx=collections.Counter()
    for k,n in clean.items():ctx[k[:5]]+=n
    locations=sorted({k[0] for k in ctx});transects=sorted({k[:2] for k in ctx})
    pts=sorted({k[:3] for k in ctx})
    good=[p for p in pts if all(ctx[p+(se,ha)]>0 for se in ["Edge1","Edge2"] for ha in ["C","U"])]
    rec.update(locations=locations,transects=transects,positive_contexts=sum(v>0 for v in ctx.values()),candidate_points=len(pts),matched_points=len(good),labels=labels,matched_points_by_transect={"|".join(k):sum(p[:2]==k for p in good) for k in transects})
    scenarios={}
    for habitat in ["all","primary","secondary"]:
        use=[p for p in good if habitat=="all" or (Decimal(p[2])>0 if habitat=="primary" else Decimal(p[2])<0)]
        for roster in ["named","all_labels"]:
            rr=[]
            for loc,tr in transects:
                ps=[p for p in use if p[:2]==(loc,tr)]
                if not ps:continue
                for s in (sorted(NAMED) if roster=="named" else labels):
                    def count(se,ha):return sum(clean[p+(se,ha,s)] for p in ps)
                    rr.append(row(loc+"|"+tr,loc,s,count("Edge1","U"),count("Edge1","C"),count("Edge2","U"),count("Edge2","C")))
            for cut in [5,10,25]:
                scenarios[f"{habitat}|{roster}|{cut}"]=panel(rr,cut,["block","location"])
    return {"status":"scored","source_audit":rec,"named_dictionary":NAMED,"scenarios":scenarios}
def strip_ledger(d):
    if isinstance(d,dict):return {k:strip_ledger(v) for k,v in d.items() if k not in ["predictions","observed","omit_block"]}
    if isinstance(d,list):return [strip_ledger(x) for x in d]
    return d
def short(d):
    a=strip_ledger(d)
    # For logs retain all scenario summary metrics but avoid very long duplicated block detail.
    def s(x):
        if isinstance(x,dict):return {k:s(v) for k,v in x.items() if k not in ["by_block","by_location","by_label"]}
        if isinstance(x,list):return [s(v) for v in x]
        return x
    result=s(a)
    for source,key in [("yoh","all|named|10"),("greensboro","Summer->Fall|wild|10"),("amana","all|10"),("amana","IPS9|5")]:
        if key in a[source].get("scenarios",{}):
            result[source]["scenarios"][key]=a[source]["scenarios"][key]
    return result
def main():
    out={"protocol":"d09608b8d9aad19bcbb49df1627d941b09c3ff65","admission":"de8caa422a7355d7629ac90af7ababf826fff32d","amana":amana(),"greensboro":greensboro()}
    try:out["yoh"]=yoh()
    except Exception as e:out["yoh"]={"status":"source_or_audit_stop","error":type(e).__name__+": "+str(e)}
    out["audit"]=dict(audit)
    out["scope"]="Recorded layer allocation only; same campaigns, nominal effort, conditional positive context and count eligibility; no causal resource or true altitude effect."
    (OUT/"full_result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
    (OUT/"summary.json").write_text(json.dumps(strip_ledger(out),indent=2,allow_nan=False))
    print("IPS13_REPORT="+json.dumps(short(out),separators=(",",":"),allow_nan=False),flush=True)
if __name__=="__main__":main()
