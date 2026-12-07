"""IPS11B: observed seasonal ripe-fruit scores and held-year diagnostics."""
import base64,collections,csv,gzip,hashlib,io,json,math,pathlib,statistics,zipfile
import openpyxl
from ips11_intake import fetch
OUT=pathlib.Path("ips11b_output");OUT.mkdir(exist_ok=True)
PINS=[
("80210","Almeida_and_Viani_2020.xlsx","2deb97d4acb0bdec9055c440aec2b8d6dc318ff62f67945cbcf338598ba06f1b"),
("418563","Santana_et_al._Piper_fruit_traits_dryad.xlsx","5d3d98da352d045b873cde832335a1d4e43a40cfd0c913cad05b709f25d184cc")]
def workbook(pin):
    vid,name,h=pin
    raw=fetch("https://datadryad.org/api/v2/versions/"+vid+"/download")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        files=[x for x in z.infolist() if pathlib.Path(x.filename).name==name]
        assert len(files)==1
        b=z.read(files[0])
    assert hashlib.sha256(b).hexdigest()==h
    with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
    return openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
def records(ws):
    rr=iter(ws.values);h=next(rr);assert len(set(h))==len(h)
    return [dict(zip(h,r)) for r in rr if any(x is not None for x in r)]
def norm(s):return " ".join(str(s).casefold().split())
def group(a,key):
    o=collections.defaultdict(list)
    for r in a:o[key(r)].append(r)
    return o
def mean(a):return statistics.fmean(a)
def rate(a):
    return sum(v>0 for v in a)/len(a) if a else None
def score_summary(a):
    return {"n":len(a),"positive":sum(v>0 for v in a),"fraction":rate(a),"mean_fournier":mean(a) if a else None}
MONTHS=["september","october","november","december","january","february","march","april","may","june","july","august"]
FOCUS={"cecropia pachystachya","ficus adhatodifolia","ficus guaranitica","ficus enormis","ficus luschnathiana"}
TARGET={"artibeus_concolor","artibeus_lituratus","artibeus_obscurus","artibeus_planirostris","carollia_brevicauda","carollia_perspicillata","chiroderma_villosum","glossophaga_soricina","rhinophylla_pumilio"}
def main():
    wb=workbook(PINS[0]);data=records(wb["data"]);meta=[[str(x) if x is not None else None for x in r[:2]] for r in wb["metadata"].values if any(x is not None for x in r)];wb.close()
    assert len(data)==18000
    rows=[];missing=collections.Counter();variants=collections.defaultdict(set);ids=collections.defaultdict(set)
    for r in data:
        name=norm(r["Scientific name"]);variants[name].add(str(r["Scientific name"]))
        i=r["Tree identification"];month=norm(r["Month"]);year=r["Year"];cohort=r["Planting year"];v=r["Intensity of ripe fruits"]
        assert isinstance(i,int) and month in MONTHS and isinstance(year,int) and isinstance(cohort,int)
        cycle=year if month in MONTHS[:4] else year-1
        assert cycle in [2015,2016]
        ids[i].add((name,cohort))
        if type(v) is int:
            assert 0<=v<=4
        else:
            missing[str(v)]+=1;v=None
        rows.append({"id":i,"species":name,"cohort":cohort,"cycle":cycle,"month":month,"score":v})
    keys=[(r["id"],r["cycle"],r["month"]) for r in rows]
    assert len(rows)==18000 and len(ids)==750 and all(len(v)==1 for v in ids.values())
    assert all(len(a)==24 for a in group(rows,lambda r:r["id"]).values())
    assert len(variants)==16
    expected={(cy,mo) for cy in [2015,2016] for mo in MONTHS}
    bad={i for i,a in group(rows,lambda r:r["id"]).items() if len({(r["cycle"],r["month"]) for r in a})!=24 or {(r["cycle"],r["month"]) for r in a}!=expected}
    assert len(set(keys))==17860
    raw_focus=[r for r in rows if r["species"] in FOCUS]
    excluded_species=dict(collections.Counter(next(iter(ids[i]))[0] for i in bad))
    calendar_audit={"original_rows":len(rows),"original_trees":len(ids),"original_unique_keys":len(set(keys)),"excluded_trees":len(bad),"excluded_rows":sum(r["id"] in bad for r in rows),"excluded_trees_by_species":excluded_species,"original_focus_rows":len(raw_focus)}
    focus=[r for r in raw_focus if r["id"] not in bad]
    focus_names={r["species"] for r in focus}
    assert len({(r["id"],r["cycle"],r["month"]) for r in focus})==len(focus)
    calendar_audit["retained_source_trees"]=len(ids)-len(bad)
    calendar_audit["retained_focus_species"]=sorted(focus_names)
    calendar_audit["retained_focus_trees"]=len({r["id"] for r in focus})
    observed=[r for r in focus if r["score"] is not None]
    monthly=[]
    for (s,cy,mo),a in sorted(group(focus,lambda r:(r["species"],r["cycle"],MONTHS.index(r["month"]))).items()):
        q=[r["score"] for r in a if r["score"] is not None]
        monthly.append({"species":s,"cycle":cy,"month":MONTHS[mo],"scheduled":len(a),**score_summary(q)})
    assert len(monthly)==24*len(focus_names) and all(r["n"] for r in monthly)
    species={}
    for s in sorted(focus_names):
        m=[r for r in monthly if r["species"]==s]
        y={}
        for cy in [2015,2016]:
            q=[r for r in m if r["cycle"]==cy]
            y[str(cy)]={"months_positive":sum(r["positive"]>0 for r in q),"mean_ripe_fraction":mean(r["fraction"] for r in q),"mean_fournier":mean(r["mean_fournier"] for r in q),"peak_months":[r["month"] for r in q if r["fraction"]==max(x["fraction"] for x in q)],"max_ripe_fraction":max(r["fraction"] for r in q)}
        a=[r["fraction"] for r in m if r["cycle"]==2015];b=[r["fraction"] for r in m if r["cycle"]==2016]
        species[s]={"trees":len({r["id"] for r in focus if r["species"]==s}),"observed_tree_months":sum(r["n"] for r in m),"missing_tree_months":sum(r["scheduled"]-r["n"] for r in m),"by_cycle":y,"month_profile_MAE":mean(abs(x-y) for x,y in zip(a,b)),"profile_correlation":statistics.correlation(a,b) if len(set(a))>1 and len(set(b))>1 else None}
    # Every scored month has the same matched tree IDs in both years.
    complete={i for i,a in group(focus,lambda r:r["id"]).items() if all(r["score"] is not None for r in a)}
    def transfer(strict):
        rr=[r for r in observed if not strict or r["id"] in complete]
        scores=[];support=[]
        for (s,c),rs in sorted(group(rr,lambda r:(r["species"],r["cohort"])).items()):
            d={(r["cycle"],r["month"],r["id"]):r["score"] for r in rs}
            pairs=[]
            for mo in MONTHS:
                a={i for cy,m,i in d if cy==2015 and m==mo};b={i for cy,m,i in d if cy==2016 and m==mo};ids=sorted(a&b)
                pairs.append((mo,ids))
            if min(len(ids) for mo,ids in pairs)<5:
                support.append({"species":s,"cohort":c,"eligible":False,"counts":[len(ids) for mo,ids in pairs]});continue
            support.append({"species":s,"cohort":c,"eligible":True,"counts":[len(ids) for mo,ids in pairs]})
            for train,test in [(2015,2016),(2016,2015)]:
                annual=[d[(train,mo,i)] for mo,ids in pairs for i in ids]
                p0=(sum(x>0 for x in annual)+.5)/(len(annual)+1)
                z0=mean(annual)/4
                for mo,ids in pairs:
                    tr=[d[(train,mo,i)] for i in ids];te=[d[(test,mo,i)] for i in ids]
                    p1=(sum(x>0 for x in tr)+.5)/(len(tr)+1);z1=mean(tr)/4
                    def ce(p):return mean(-(math.log(p) if x>0 else math.log1p(-p)) for x in te)
                    def mse(p):return mean((x/4-p)**2 for x in te)
                    scores.append({"species":s,"cohort":c,"train":train,"test":test,"month":mo,"n":len(ids),"annual_ce":ce(p0),"monthly_ce":ce(p1),"annual_mse":mse(z0),"monthly_mse":mse(z1)})
        if not scores:return {"status":"support_stop","support":support}
        metrics=["annual_ce","monthly_ce","annual_mse","monthly_mse"]
        def ag(a):
            return {k:mean(r[k] for r in a) for k in metrics}
        folds=[{"species":s,"cohort":c,"test":y,**ag(a)} for (s,c,y),a in group(scores,lambda r:(r["species"],r["cohort"],r["test"])).items()]
        by_species={s:{**ag(a),"cohorts":len({r["cohort"] for r in a})} for s,a in group(folds,lambda r:r["species"]).items()}
        supported=[s for s,a in by_species.items() if a["cohorts"]>=2]
        avg=ag([by_species[s] for s in supported]) if supported else None
        by_year={str(y):ag([ag(a) for s,a in group([r for r in folds if r["test"]==y and r["species"] in supported],lambda r:r["species"]).items()]) for y in [2015,2016]} if supported else {}
        omission={s:ag([by_species[t] for t in supported if t!=s]) for s in supported} if len(supported)>1 else {}
        return {"status":"scored","support":support,"month_scores":scores,"cohort_year_scores":folds,"species":by_species,"supported_species":supported,"overall":avg,"by_test_year":by_year,"omit_species":omission}
    wb=workbook(PINS[1]);pr=records(wb["Sheet1"]);wb.close();assert len(pr)==34
    piper=[]
    for r in pr:
        n=r["Fruiting phenology (months with fruit/year)"];assert type(n) is int and 1<=n<=12
        piper.append({"name":r["Species"],"normalized":norm(r["Species"]),"duration_months":n,"literature_bat_diet":r["In bat diet"],"ecotype":r["Ecotype"]})
    assert len({r["normalized"] for r in piper})==34
    raw=pathlib.Path("ips11_inputs/b58f.zip").read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        ledger=list(csv.DictReader(io.StringIO(z.read("resource_source_ledger.csv").decode("utf-8-sig"))))
    compact=gzip.decompress(base64.b64decode(pathlib.Path("ips11_inputs/input.b64").read_bytes()))
    assert hashlib.sha256(compact).hexdigest()=="22f9d5a1b53bb8338198421a2f6d1b5071759f2a649c75e411ba467a57350541"
    D=json.loads(compact);names=collections.defaultdict(set)
    for r in ledger:
        if r["status"]=="matched" and r["Interaction"]=="Frugivory" and r["accepted_id"] and r["accepted_name"]:
            names[r["accepted_id"]].add(norm(r["accepted_name"]))
    match={}
    for i,p in enumerate(D["plants"]):
        n=names[str(p[0])]
        if len(n)==1:match[i]=next(iter(n))
    pset={r["normalized"] for r in piper}
    pmap={r["normalized"]:r for r in piper}
    bats={}
    for s,orig,matched,fs in D["species"]:
        if s not in TARGET:continue
        ix=[i for i,n in fs];assert len(set(ix))==len(ix)
        exact={match[i] for i in ix if i in match}
        itu=sorted(exact&focus_names); pp=sorted(exact&pset)
        b={"compact_documented_food_labels":len(ix),"exact_name_labels":len(exact),"itu_matches":itu,"itu_fraction":len(itu)/len(ix),"piper_matches":pp,"piper_fraction":len(pp)/len(ix),"piper_durations":{n:pmap[n]["duration_months"] for n in pp}}
        if len(itu)>=2:
            b["restricted_itu_index"]=[]
            for cy in [2015,2016]:
                for mo in MONTHS:
                    a=[r for r in monthly if r["species"] in itu and r["cycle"]==cy and r["month"]==mo]
                    assert len(a)==len(itu)
                    b["restricted_itu_index"].append({"cycle":cy,"month":mo,"mean_fraction":mean(r["fraction"] for r in a),"mean_normalized_score":mean(r["mean_fournier"]/4 for r in a)})
        bats[s]=b
    assert set(bats)==TARGET
    top=json.loads(pathlib.Path("ips11_inputs/ips10_result.json").read_text())
    priority=[{"rank":r["rank"],"name":r["name"],"itu_monthly":norm(r["name"]) in focus_names,"la_selva_duration":norm(r["name"]) in pset} for r in top["top"][:10]]
    out={"protocol":"6fb218661ebddc26b4e6473f7ab2dca81d5a238f","date_amendment":"12ddf5c05c35e3d197d8723a2afc79e46a13ae35","status":"COMPLETE_SEASONAL_NOT_HEIGHT","scope":"Measured ordinal ripe intensity in one restoration landscape; annual duration composite from another landscape; no new height or bat observation.","input":{"source_rows":len(rows),"tree_ids":len(ids),"normalized_species":len(variants),"name_variants":{k:sorted(v) for k,v in variants.items()},"missing_ripe_tokens":dict(missing),"calendar_audit":calendar_audit,"focus_rows":len(focus),"focus_observed":len(observed),"focus_complete_trees":len(complete),"metadata":meta},"itu_monthly":monthly,"itu_species":species,"transfer":{"paired":transfer(False),"complete24":transfer(True)},"piper":piper,"piper_duration_summary":{"min":min(r["duration_months"] for r in piper),"max":max(r["duration_months"] for r in piper),"median":statistics.median(r["duration_months"] for r in piper),"all_year":sum(r["duration_months"]==12 for r in piper)},"exact_food_linkage":bats,"priority_top10":priority}
    (OUT/"summary.json").write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
    with (OUT/"monthly_ripe_scores.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(monthly[0]));w.writeheader();w.writerows(monthly)
    for arm,v in out["transfer"].items():
        if "month_scores" in v:
            with (OUT/(arm+"_held_year_scores.csv")).open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(v["month_scores"][0]));w.writeheader();w.writerows(v["month_scores"])
    # Full summary retained as artifact; compact score readback in logs.
    log={**out,"transfer":{k:{x:y for x,y in v.items() if x not in ["month_scores","cohort_year_scores"]} for k,v in out["transfer"].items()}}
    print("IPS11B_REPORT="+json.dumps(log,separators=(",",":"),ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
