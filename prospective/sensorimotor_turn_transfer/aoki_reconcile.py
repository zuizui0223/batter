import collections, csv, hashlib, io, itertools, json, math, pathlib, statistics, zipfile
from collections import defaultdict,Counter
from statistics import mean
P=pathlib.Path("source/aoki.zip")
assert hashlib.sha256(P.read_bytes()).hexdigest()=="388694476fdfbc98bbfddd273773a9371551ec6d53cac5fe349f9f7dd8eb545a"
spmap={"R. nippon":"R. nippon","M. fuliginosus":"M. fuliginosus"}
species=list(spmap);envs=["Env1","Env2","Env3"]
def h(b):return hashlib.sha256(b).hexdigest()
def finite(x):
    try:
        v=float(x)
        return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def wrap(x):return (x+180)%360-180
with zipfile.ZipFile(P) as z:
    assert z.testzip() is None
    def member(suffix,sha):
        names=[n for n in z.namelist() if n.endswith(suffix)];assert len(names)==1,names
        b=z.read(names[0]);assert h(b)==sha,(names,h(b))
        return b.decode("utf-8-sig")
    s=member("/Statistics/angle_kiku_yubi.csv","a7e7076d3ebd9bc8a1038c92ae5be9f3dff459db56166ac28f0e186dec5cdc43")
    raw=list(csv.DictReader(io.StringIO(s)))
    stats=[];bad=[]
    for j,r in enumerate(raw,2):
        a=finite(r["ANGLE"]);sp=r["BAT"].strip();e=r["ENV"].strip();bat=r["BAT_NUM"].strip()
        if a is None or not 0<=a<=180 or sp not in species or e not in envs or not bat:
            bad.append({"line":j,"row":r});continue
        stats.append({"species":sp,"bat":bat,"env":e,"angle":a})
    fig=[];invalid=[];err=0.;signederr=0.;fig_counts=Counter()
    for sp,suffix,sha in [(species[0],"/Fig2/角度差_キク.csv","ed561cbe5101f18135d959945fc874637767fe6a3183b8f94f159c17a7d25330"),(species[1],"/Fig2/角度差_ユビ.csv","8e1a5441738d3c569b6bc0c71d12c19fc940f4a892877b1ac2527a318e24f192")]:
        f=list(csv.reader(io.StringIO(member(suffix,sha))))
        for k,e in enumerate(envs):
            col=f[0].index(e)
            assert f[0][col+1]==f"Bat{k+1}" and f[0][col+3]==f"頭部方向{k+1}" and f[0][col+4]==f"放射方向{k+1}" and f[0][col+6]==f"角度差{k+1}"
            bat_id=None;trial_id=None
            for ln,r in enumerate(f[1:],2):
                q=(r+[""]*30)[col:col+7]
                if not any(x.strip() for x in q):
                    bat_id=None;trial_id=None
                    continue
                eid,bat,trial,hd,bm,sg,an=q;hd,bm,sg,an=map(finite,[hd,bm,sg,an])
                carried_bat=not bool(bat.strip());carried_trial=not bool(trial.strip())
                if bat.strip() and bat.strip()!=bat_id:
                    bat_id=bat.strip();trial_id=None
                if trial.strip():trial_id=trial.strip()
                if any(x is None for x in [hd,bm,sg,an]) or not 0<=an<=180 or not bat_id or not trial_id:
                    invalid.append({"species":sp,"layout":e,"line":ln,"cells":q,"current_bat":bat_id,"current_trial":trial_id})
                    bat_id=None;trial_id=None
                    continue
                delta=wrap(bm-hd)
                err=max(err,abs(abs(delta)-an));signederr=max(signederr,abs(wrap(delta-sg)))
                fig.append({"species":sp,"bat":bat_id,"env":e,"trial":trial_id,"head":hd,"beam":bm,"angle":an,"signed":sg,"line":ln,"carried_bat":carried_bat,"carried_trial":carried_trial})
                fig_counts[(sp,e)]+=1
key=lambda r:(r["species"],r["bat"],r["env"],round(r["angle"],6))
a,b=Counter(map(key,stats)),Counter(map(key,fig))
missing=a-b;extra=b-a
reconciled=not missing and not extra and not invalid and err<1e-5
audit={"stat_rows":len(raw),"stat_valid":len(stats),"stat_invalid":bad,"figure_valid":len(fig),"figure_invalid":invalid,"max_abs_angle_error_deg":err,"max_signed_angle_error_deg":signederr,"multiset_missing":[[list(k),v] for k,v in missing.items()],"multiset_extra":[[list(k),v] for k,v in extra.items()],"reconciled":reconciled,"carried_bat_rows":sum(r["carried_bat"] for r in fig),"carried_trial_rows":sum(r["carried_trial"] for r in fig),"signed_mismatch_rows":sum(abs(wrap(wrap(r["beam"]-r["head"])-r["signed"]))>1e-5 for r in fig)}
cells=defaultdict(list)
for r in stats:cells[(r["species"],r["bat"],r["env"])].append(r["angle"])
roster={sp:sorted({bat for s,bat,e in cells if s==sp}) for sp in species}
complete={sp:[bat for bat in roster[sp] if all((sp,bat,e) in cells for e in envs)] for sp in species}
cell_table=[{"species":s,"bat":bat,"env":e,"n":len(v),"mean":mean(v),"sd":statistics.stdev(v) if len(v)>1 else None} for (s,bat,e),v in sorted(cells.items())]
support={"all_bats":roster,"complete_bats":complete,"cells":cell_table,"species_pulse_summary":{sp:{"n":sum(len(v) for (s,_,_),v in cells.items() if s==sp),"mean":mean([v for r in stats if r["species"]==sp for v in [r["angle"]]])} for sp in species}}
passed=all(len(roster[s])>=4 and len(complete[s])>=3 for s in species)
out={"audit":audit,"support":support,"gate_pass":passed}
if passed:
    q=[r for r in cell_table if r["bat"] in complete[r["species"]]]
    groups={(s,bat):mean([r["mean"] for r in q if r["species"]==s and r["bat"]==bat]) for s in species for bat in complete[s]}
    means={s:mean([v for (sp,b),v in groups.items() if sp==s]) for s in species}
    d=means[species[0]]-means[species[1]]
    perenv={e:{s:mean([r["mean"] for r in q if r["species"]==s and r["env"]==e]) for s in species} for e in envs}
    vals=list(groups.values());n=len(complete[species[0]])
    dist=[]
    for ix in itertools.combinations(range(len(vals)),n):
        a=set(ix);dist.append(mean([v for i,v in enumerate(vals) if i in a])-mean([v for i,v in enumerate(vals) if i not in a]))
    delete=[]
    for k in groups:
        m={s:mean([v for key,v in groups.items() if key[0]==s and key!=k]) for s in species};delete.append(m[species[0]]-m[species[1]])
    out["descriptive"]={"species_means":means,"difference_R_minus_M":d,"by_layout":perenv,"bat_means":[{"species":s,"bat":b,"mean":v} for (s,b),v in groups.items()],"delete_minmax":[min(delete),max(delete)],"balanced_label_reference":{"extreme":sum(abs(x)>=abs(d)-1e-12 for x in dist),"total":len(dist),"p":sum(abs(x)>=abs(d)-1e-12 for x in dist)/len(dist)}}
    def forecasts(mode):
        predictions=[];models=["N","S","E","SE","SEI"] if mode=="bat" else ["N","S"]
        for r in q:
            tr=[v for v in q if (mode not in ("bat","both") or (v["species"],v["bat"])!=(r["species"],r["bat"])) and (mode not in ("layout","both") or v["env"]!=r["env"])]
            n=mean([v["mean"] for v in tr]);s=mean([v["mean"] for v in tr if v["species"]==r["species"]]);pred={"N":n,"S":s}
            if mode=="bat":
                e=mean([v["mean"] for v in tr if v["env"]==r["env"]]);se=mean([v["mean"] for v in tr if v["species"]==r["species"] and v["env"]==r["env"]])
                pred.update({"E":e,"SE":s+e-n,"SEI":se})
            y=r["mean"]
            predictions.append({**r,"prediction":pred,"loss":{k:(v-y)**2 for k,v in pred.items()},"abs_error":{k:abs(v-y) for k,v in pred.items()},"train_cells":len(tr)})
        summary={m:{"mse":mean([r["loss"][m] for r in predictions]),"mae":mean([r["abs_error"][m] for r in predictions])} for m in models}
        def contrast(a,b):
            gain=[r["loss"][a]-r["loss"][b] for r in predictions]
            perbat={f"{s}|{bat}":mean([r["loss"][a]-r["loss"][b] for r in predictions if r["species"]==s and r["bat"]==bat]) for s,bat in groups}
            perlayout={e:mean([r["loss"][a]-r["loss"][b] for r in predictions if r["env"]==e]) for e in envs}
            v=list(perbat.values());loo=[mean([x for j,x in enumerate(v) if i!=j]) for i in range(len(v))]
            return {"mean_gain":mean(gain),"relative_mse_reduction_pct":100*(1-summary[b]["mse"]/summary[a]["mse"]) if summary[a]["mse"] else None,"bat_wins":sum(x>0 for x in v),"by_bat":perbat,"by_layout":perlayout,"delete_minmax":[min(loo),max(loo)]}
        return {"scores":summary,"predictions":predictions,"contrasts":{a+"_"+b:contrast(a,b) for a,b in ([("N","S"),("S","SE"),("S","SEI"),("SE","SEI")] if mode=="bat" else [("N","S")])}}
    out["forecast"]={mode:forecasts(mode) for mode in ["bat","layout","both"]}
else:out["stop"]="insufficient complete bat/layout cells"
# Exact circular union lengths, using fixed identical width for head-locked and observed.
def intervals(centres,width):
    pieces=[]
    for c in centres:
        lo=(c-width/2)%360;hi=lo+width
        pieces.append((lo,min(360,hi)))
        if hi>360:pieces.append((0,hi-360))
    ans=[]
    for a,b in sorted(pieces):
        if not ans or a>ans[-1][1]:ans.append([a,b])
        else:ans[-1][1]=max(ans[-1][1],b)
    return ans
def leng(x):return sum(b-a for a,b in x)
def overlap(a,b):return sum(max(0,min(y,v)-max(x,u)) for x,y in a for u,v in b)
def span(x):
    a=sorted([y%360 for y in x])
    return 360-max([y-x for x,y in zip(a,a[1:])]+[360+a[0]-a[-1]])
if reconciled and passed:
    t=defaultdict(list);missing_trial=0
    for r in fig:
        if r["bat"] not in complete[r["species"]]:continue
        if not r["trial"]:missing_trial+=1;continue
        t[(r["species"],r["bat"],r["env"],r["trial"])].append(r)
    covered=[]
    for (s,bat,e,k),z in sorted(t.items()):
        if len(z)<5:continue
        head=[r["head"] for r in z];beam=[r["beam"] for r in z];rec={"species":s,"bat":bat,"env":e,"trial":k,"n":len(z),"head_span":span(head),"beam_span":span(beam),"widths":{}}
        for w in [30,60,90]:
            a,b=intervals(head,w),intervals(beam,w);aa,bb=leng(a),leng(b);i=overlap(a,b)
            rec["widths"][str(w)]={"head":aa,"beam":bb,"gain":bb-aa,"novel":bb-i,"novel_fraction":(bb-i)/bb}
        covered.append(rec)
    def aggregate(s,w):
        sub=[r for r in covered if r["species"]==s]
        bb={}
        for bat in sorted({r["bat"] for r in sub}):
            z=[r for r in sub if r["bat"]==bat]
            ee=sorted({r["env"] for r in z})
            bb[bat]={k:mean([mean([r["widths"][str(w)][k] for r in z if r["env"]==e]) for e in ee]) for k in ["head","beam","gain","novel","novel_fraction"]}
            bb[bat]["layouts"]=len(ee);bb[bat]["trials"]=len(z)
        if not bb:return None
        vals=[v["gain"] for v in bb.values()]
        return {"mean":{k:mean([v[k] for v in bb.values()]) for k in ["head","beam","gain","novel","novel_fraction"]},"by_bat":bb,"positive_bats":sum(v>0 for v in vals),"negative_bats":sum(v<0 for v in vals),"delete_range":[min(mean([v for j,v in enumerate(vals) if i!=j]) for i in range(len(vals))),max(mean([v for j,v in enumerate(vals) if i!=j]) for i in range(len(vals)))] if len(vals)>1 else None}
    out["geometry"]={"missing_trial_rows":missing_trial,"total_trial_keys":len(t),"eligible_trials":len(covered),"trials":covered,"summary":{str(w):{s:aggregate(s,w) for s in species} for w in [30,60,90]}}
else:out["geometry"]={"stop":"figure-to-statistics multiset or primary support gate"}
pathlib.Path("AOKI_RESULT.json").write_text(json.dumps(out,indent=2,ensure_ascii=False))
print("RESULT_JSON",json.dumps(out,ensure_ascii=False,separators=(",",":")))
