import csv, io, json, math, zipfile, hashlib, collections, pathlib, datetime, statistics
from collections import defaultdict
ROOT=pathlib.Path("recovered")
expected={"Plots.csv":"fdbbeb5fac65afb362d0d836e64593d2c0db64e45e2999b1890594e171faed46","Climate.csv":"89060b13c2d56e0226f56b84f79986523daf3a68fffef72b78395b86cc65455e","Feeding_buzz.csv":"d199e454dccb069461cd82f2701f4fdccd50a046a9070dfbf99c8957f192ba9b","Batscope.csv":"f188d6965cd7bf9f5583a8ac78cd2ca9cfc081a61a496616bf9d934038b3bb4f","Transmission_ambient.csv":"3857ea7c4864949198506d7582015c79fa99eba1eff4cd7b4f49b06a07b8629c","Invertebrates_raw.csv":"daa55c90ff050d90c76fc8c3f3947a28b2d17482d06cdfb8613375ff9ec046c8"}
def num(v):
    try:
        n=float(v)
        return n if math.isfinite(n) else None
    except (ValueError, TypeError): return None
def mean(a):return statistics.mean(a)
def date(v):
    return datetime.datetime.strptime(v,"%Y%m%d").date()
with zipfile.ZipFile(ROOT/"source.zip") as z:
    assert z.testzip() is None
    D={}
    for f,h in expected.items():
        b=z.read(f);assert hashlib.sha256(b).hexdigest()==h, f
        t=b.decode("utf-8-sig")
        D[f[:-4]]=list(csv.DictReader(io.StringIO(t),dialect=csv.Sniffer().sniff(t[:8192],delimiters=",;\t")))
plots={r["plot"]:r for r in D["Plots"]}
assert len(plots)==35
bat=defaultdict(list);prey=defaultdict(list)
for r in D["Batscope"]: bat[(r["plot"],r["date_YYYYMMDD"])].append(r)
for r in D["Invertebrates_raw"]:prey[(r["plot"],r["date_YYYYMMDD"])].append(r)
buzz={}
for r in D["Feeding_buzz"]:
    k=(r["plot"],r["date"]);assert k not in buzz
    buzz[k]=num(r["feeding_buzz"]);assert buzz[k] is not None and buzz[k]>=0
assert set(buzz)<=set(bat)
matched=sorted(set(bat)&set(prey))
assert len(matched)==23 and len(set(k[0] for k in matched))==23
assert sum(1 for r in D["Invertebrates_raw"] if r["order"]=="")==13
assert sum(1 for r in D["Invertebrates_raw"] if r["order"] in ("diptera","lepidoptera"))==872
ambient=defaultdict(list);signal=defaultdict(list)
for r in D["Transmission_ambient"]:
    v=num(r["amplitude_dB"]); d=num(r["distance_m"])
    if v is None:continue
    if r["type"]=="ambient":ambient[(r["plot"],r["channel"])].append(v)
    if r["type"]=="signal" and d is not None and d>3:signal[(r["plot"],r["direction"],r["channel"])].append((math.log(d),v))
radii=defaultdict(list);calib=[]
for (p,d,ch),xy in sorted(signal.items()):
    xs,ys=zip(*xy)
    a=ambient.get((p,ch),[])
    info={"plot":p,"direction":d,"channel":ch,"n":len(xy),"distinct_dist":len(set(xs)),"ambient_n":len(a)}
    if not a or len(set(xs))<2:info["stop"]="no ambient or distance variation"
    else:
        mx,my=mean(xs),mean(ys);slope=sum((x-mx)*(y-my) for x,y in xy)/sum((x-mx)**2 for x in xs)
        intercept=my-slope*mx;info.update({"slope":slope,"intercept":intercept,"ambient":mean(a)})
        if slope>=0:info["stop"]="nonnegative slope"
        else:
            try:
                r=math.exp((mean(a)-intercept)/slope)
                if not math.isfinite(r) or r<=0:raise ValueError()
                radii[(p,d)].append(r);info["radius"]=r
            except (OverflowError,ValueError):info["stop"]="invalid extinction radius"
    calib.append(info)
source_imputed={"BS11.4","BS12.6","C5","H1","H2","H4"}
area={};area_diag=[]
for p,r in sorted(plots.items()):
    ds=["front","back"] if r["habitat"]=="Hedgerows" else ["front"]
    have={d:mean(radii[p,d]) for d in ds if radii[p,d]}
    stop="explicit source-imputation plot" if p in source_imputed else ("missing measured direction" if len(have)!=len(ds) else "")
    if not stop:area[p]=mean([(math.pi*v)**2/10000 for v in have.values()])
    area_diag.append({"plot":p,"habitat":r["habitat"],"radius_by_direction":have,"stop":stop,"area":area.get(p)})
groups={"Myotis myotis":"narrow","Myotis nattereri":"narrow","Myotis sp.":"narrow","Plecotus sp.":"narrow",
"Barbastella barbastellus":"edge","Pipistrellus pipistrellus":"edge","Pipistrellus pygmaeus":"edge","Pipistrellus nathusii":"edge","Pipistrellus sp.":"edge","P.pipistrellus-P.nathusii":"edge",
"Eptesicus nilssonii":"open","Eptesicus sp.":"open","Nyctalus leisleri":"open","Eptesicus serotinus":"open","Nyctalus noctula":"open","Nyctalus sp.":"open","Vespertilio murinus":"open","Eptesicus-Vespertilio":"open","Nyctalus-Eptesicus":"open","Nyctalus-Vespertilio":"open","Vespertilio-Eptesicus-Nyctalus":"open"}
aliases={}
for name in ["Myotis bechsteinii","Myotis emarginatus","Myotis brandtii","Myotis daubentonii","M.brandtii-M.daubentonii","M.brandtii-M.mystacinus","M.bechsteinii-M.brandtii","M.daubentonii-M.mystacinus","M.emarginatus-M.brandtii","M.mystacinus-M.nattereri"]:aliases[name]="Myotis sp."
for name in ["Pipistrellus kuhlii","P.nathusii-P.kuhlii"]:aliases[name]="Pipistrellus sp."
for name in ["Plecotus auritus","Plecotus austriacus"]:aliases[name]="Plecotus sp."
aliases.update({"N.leisleri-V.murinus":"Nyctalus-Eptesicus","E.serotinus-V.murinus":"Eptesicus-Vespertilio"})
activity={};nlabels=0;ndup=0
for k,rr in bat.items():
    counts=collections.Counter(); dedup=collections.Counter()
    for r in rr:
        d=num(r["Duration_s"]);assert d is not None and d>=0
        gg=[]
        for j in [1,2,3]:
            a=r["Verification "+str(j)]
            if a:
                g=groups[aliases.get(a,a)];gg.append(g);counts[g]+=d;nlabels+=1
        for g in set(gg):dedup[g]+=d
        ndup+=len(gg)-len(set(gg))
    activity[k]={"raw":dict(counts),"dedup":dict(dedup)}
assert nlabels==3014, nlabels
weather=defaultdict(list);time_example=D["Climate"][0]["time"]
for r in D["Climate"]:
    t=datetime.datetime.fromisoformat(r["time"].replace("Z","+00:00"))
    if t.hour>22 or (t.hour<6 and t.month in [7,8,9]):
        x=[num(r["temperature"]),num(r["wind_speed"])]
        if all(v is not None for v in x):weather[t.strftime("%Y%m%d")].append(x)
rows=[];excluded=[]
for p,dt in matched:
    k=(p,dt);pr=plots[p];x=[num(pr["percent_intensive_1000m"]),num(pr["percent_forest_1000m"])]
    w=weather.get(dt,[])
    if p not in area or not w or any(v is None for v in x):
        excluded.append({"plot":p,"date":dt,"area":p in area,"weather_n":len(w),"landscape":x});continue
    y=activity[k]
    rec={"site":p,"date":dt,"habitat":pr["habitat"],"doy":date(dt).timetuple().tm_yday,"intensive":x[0],"forest":x[1],"temp":mean([v[0] for v in w]),"wind":mean([v[1] for v in w]),"area":area[p],"ln_area":math.log(area[p]),"prey":sum(r["order"] in ["diptera","lepidoptera"] for r in prey[k]),"buzz":buzz.get(k,0)}
    rec["ln_prey"]=math.log1p(rec["prey"])
    for g in ["edge","narrow","open"]:
        rec[g]=round(y["raw"].get(g,0));rec[g+"_dedup"]=round(y["dedup"].get(g,0))
    rows.append(rec)
h=collections.Counter(r["habitat"] for r in rows);n=len(rows)
support=n>=15 and len(h)>=4 and min(h.values())>=2 and len(set(r["date"] for r in rows))>=5
report={"source_keys":{"bat":len(bat),"prey":len(prey),"buzz":len(buzz),"matched":len(matched),"date_only_extra":[list(k) for k in sorted(set(bat)-set(prey)) if k[1] in set(v[1] for v in prey)]},"calibration":calib,"area_diagnostics":area_diag,"raw_verification_records":nlabels,"within_group_duplicate_labels":ndup,"climate_time_example":time_example,"matched_excluded":excluded,"support":{"n":n,"habitats":dict(h),"dates":len(set(r["date"] for r in rows)),"buzz_positive":sum(r["buzz"]>0 for r in rows),"buzz_zero":sum(r["buzz"]==0 for r in rows),"passed":support},"rows":rows}
print("SUPPORT_JSON",json.dumps({k:v for k,v in report.items() if k not in ["rows","calibration","area_diagnostics"]},sort_keys=True))
if not support:
    pathlib.Path("RESULT.json").write_text(json.dumps(report,indent=2))
    print("RESULT_JSON",json.dumps(report));raise SystemExit(0)
# Fixed ridge, normal-equation solve (Gaussian elimination); pure Python, no package installation.
def solve(A,b):
    M=[list(r)+[y] for r,y in zip(A,b)]
    for i in range(len(M)):
        j=max(range(i,len(M)),key=lambda j:abs(M[j][i]));M[i],M[j]=M[j],M[i]
        assert abs(M[i][i])>1e-12
        v=M[i][i];M[i]=[x/v for x in M[i]]
        for j in range(len(M)):
            if j==i:continue
            f=M[j][i];M[j]=[x-f*y for x,y in zip(M[j],M[i])]
    return [r[-1] for r in M]
habitats=sorted(set(r["habitat"] for r in rows));base=["doy","intensive","forest","temp","wind"]
def fit(train,test,endpoint,model):
    cont=[] if model=="N" else base+([] if model=="H" else ["ln_area"])+(["ln_prey"] if model=="HDR" else [])
    hs=[] if model=="N" else habitats
    means={k:mean([r[k] for r in train]) for k in cont}
    scales={k:math.sqrt(mean([(r[k]-means[k])**2 for r in train])) or 1 for k in cont}
    def vec(r):return [1]+[float(r["habitat"]==h) for h in hs]+[(r[k]-means[k])/scales[k] for k in cont]
    X=[vec(r) for r in train];Y=[math.log1p(r[endpoint]) for r in train];p=len(X[0]);n=len(X)
    A=[[mean([x[i]*x[j] for x in X])+(0.1 if i==j and i>0 else 0) for j in range(p)]for i in range(p)]
    b=[mean([x[i]*y for x,y in zip(X,Y)]) for i in range(p)]
    coef=solve(A,b)
    err=max(abs(sum(v*c for v,c in zip(a,coef))-y) for a,y in zip(A,b))
    assert err<1e-9
    return [sum(v*c for v,c in zip(vec(r),coef)) for r in test],coef[-1] if model=="HDR" else None,err
def evaluate(endpoint,mode):
    if sum(r[endpoint]>0 for r in rows)<5 or len(set(r[endpoint] for r in rows))<2 or (endpoint=="buzz" and sum(r[endpoint]==0 for r in rows)<5):return {"stop":"endpoint support"}
    key="site" if mode=="site" else "date";pred=[];errors=[]
    for g in sorted(set(r[key] for r in rows)):
        tr=[r for r in rows if r[key]!=g];te=[r for r in rows if r[key]==g]
        if len(tr)<12 or len(set(r["habitat"] for r in tr))<3:continue
        d=[{"site":r["site"],"date":r["date"],"obs":math.log1p(r[endpoint]),"raw":r[endpoint]} for r in te]
        for m in ["N","H","HD","HDR"]:
            pp,c,e=fit(tr,te,endpoint,m);errors.append(e)
            for a,v in zip(d,pp):
                a[m]=v;a[m+"_loss"]=(v-a["obs"])**2
                if m=="HDR":a["prey_coef"]=c
        pred.extend(d)
    if not pred:return {"stop":"no folds"}
    metrics={m:mean([r[m+"_loss"] for r in pred]) for m in ["N","H","HD","HDR"]}
    delta=[r["HD_loss"]-r["HDR_loss"] for r in pred]
    min_delete=min(mean(delta[:i]+delta[i+1:]) for i in range(len(delta)))
    return {"n":len(pred),"coverage":len(pred)/len(rows),"dates":len(set(r["date"] for r in pred)),"mse":metrics,"prey_gain":mean(delta),"prey_gain_pct":100*(1-metrics["HDR"]/metrics["HD"]),"area_gain":metrics["H"]-metrics["HD"],"wins":sum(x>0 for x in delta),"min_delete":min_delete,"positive_coefficients":sum(r["prey_coef"]>0 for r in pred),"max_normal_residual":max(errors),"rows":pred}
scores={e:{m:evaluate(e,m) for m in ["site","date"]} for e in ["buzz","edge","narrow","open","edge_dedup","narrow_dedup","open_dedup"]}
report["scores"]=scores
pathlib.Path("RESULT.json").write_text(json.dumps(report,indent=2,sort_keys=True))
print("SUMMARY_JSON",json.dumps({e:{m:{k:v for k,v in a.items() if k!="rows"}for m,a in q.items()} for e,q in scores.items()}))
print("RESULT_JSON",json.dumps(report,separators=(",",":")))
