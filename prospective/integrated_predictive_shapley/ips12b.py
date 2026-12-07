"""IPS12B published ripe-fruit first moments: exact source linkage, no monthly imputation."""
import base64,csv,gzip,hashlib,io,json,math,pathlib,random,statistics,zipfile,collections
from datetime import date
ROOT=pathlib.Path(__file__).resolve().parent
def norm(s):return " ".join(str(s).casefold().split())
def quantile(a,q):
    a=sorted(a);i=(len(a)-1)*q;k=int(i);return a[k]+(a[min(k+1,len(a)-1)]-a[k])*(i-k)
def main():
    data=json.loads((ROOT/"IPS12B_BENTOS_RIPE_MOMENTS.json").read_text())
    rows=data["rows"];assert len(rows)==13 and len({norm(r[0]) for r in rows})==13
    names=collections.defaultdict(set)
    raw=pathlib.Path("ips12b_inputs/b58f.zip").read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        for r in csv.DictReader(io.StringIO(z.read("resource_source_ledger.csv").decode("utf-8-sig"))):
            if r["status"]=="matched" and r["Interaction"]=="Frugivory" and r["accepted_id"] and r["accepted_name"]:names[r["accepted_id"]].add(norm(r["accepted_name"]))
    b=gzip.decompress(base64.b64decode(pathlib.Path("ips12b_inputs/input.b64").read_bytes()))
    assert hashlib.sha256(b).hexdigest()=="22f9d5a1b53bb8338198421a2f6d1b5071759f2a649c75e411ba467a57350541"
    D=json.loads(b);bit=1<<D["areas"].index("BZN")
    target={"artibeus_concolor","artibeus_lituratus","artibeus_obscurus","artibeus_planirostris","carollia_brevicauda","carollia_perspicillata","chiroderma_villosum","glossophaga_soricina","rhinophylla_pumilio"}
    diets={}
    for s,orig,matched,fs in D["species"]:
        if s not in target:continue
        ix=[i for i,n in fs if D["plants"][i][1]&bit]
        diets[s]={next(iter(names[str(D["plants"][i][0])])) for i in ix if len(names[str(D["plants"][i][0])])==1}
    assert set(diets)==target
    record={norm(s):{"name":s,"month":m,"day":d,"r":r,"bat":bat} for s,m,d,r,bat in rows}
    assert all(0<=x["r"]<=1 for x in record.values())
    rng=random.Random(81712)
    checks=0;max_err=0.
    def vec(x,greg):
        # Mean dates reported by the source, month-angle interpolation.
        if greg:theta=2*math.pi*(date(2004,x["month"],x["day"]).timetuple().tm_yday-1)/366
        else:theta=2*math.pi*((x["month"]-1)*30+x["day"]-1)/360
        return x["r"]*complex(math.cos(theta),math.sin(theta))
    def evalset(ss):
        nonlocal checks,max_err
        ss=sorted(ss);out={"labels":[record[s]["name"] for s in ss],"n":len(ss)}
        if len(ss)<2:return {**out,"status":"support_stop"}
        out["status"]="scored";out["schemes"]={}
        for greg in [False,True]:
            vs=[vec(record[s],greg) for s in ss];n=len(vs);r=[abs(v) for v in vs]
            observed=abs(sum(vs)/n);ref=sum(x*x for x in r)/n**2
            cross=2*sum((v*w.conjugate()).real for i,v in enumerate(vs) for w in vs[i+1:])/n**2
            e=abs(observed**2-ref-cross);assert e<1e-12;checks+=1;max_err=max(max_err,e)
            pair=[]
            for i,v in enumerate(vs):
                for j in range(i+1,n):
                    c=(v*vs[j].conjugate()).real/(r[i]*r[j])
                    sep=math.degrees(math.acos(max(-1,min(1,c))))
                    pair.append({"a":record[ss[i]]["name"],"b":record[ss[j]]["name"],"separation_deg":sep,"separation_months":sep/30,"cos_phase":c})
            ns=[];ratios=[]
            for _ in range(10000):
                v=[a*complex(math.cos(t),math.sin(t)) for a,t in [(a,2*math.pi*rng.random()) for a in r]]
                ns.append(abs(sum(v)/n)**2)
                w=[math.exp(rng.uniform(-math.log(2),math.log(2))) for _ in r];z=sum(w)
                w=[x/z for x in w]
                ratios.append(abs(sum(a*b for a,b in zip(w,vs)))**2/sum((a*b)**2 for a,b in zip(w,r)))
            mcse=statistics.pstdev(ns)/math.sqrt(len(ns))
            assert abs(statistics.fmean(ns)-ref)<=5*mcse+1e-12
            out["schemes"]["gregorian" if greg else "month30"]={"resultant":observed,"independent_phase_rms":math.sqrt(ref),"ratio_squared":observed**2/ref,"synchronized_resultant":statistics.fmean(r),"cross_term":cross,"phase_reference_lower_fraction":(1+sum(x<=observed**2 for x in ns))/10001,"reference_mc_mean":statistics.fmean(ns),"reference_mcse":mcse,"weight_ratio_quantiles":[quantile(ratios,q) for q in [.025,.5,.975]],"weight_draws_below_independent":sum(x<1 for x in ratios)/len(ratios),"pairs":pair}
        return out
    allp=evalset(record);batp=evalset(s for s,x in record.items() if x["bat"]);bats={}
    for s,food in sorted(diets.items()):
        match=food&set(record);v=evalset(match);v["regional_labels"]=len(food);v["coverage"]=len(match)/len(food) if food else None;bats[s]=v
    out={"protocol":"51dac537c54e3f8310fc57adfec1952b1ed69ead","source":data["source"],"n_plants":len(rows),"all_reference":allp,"bat_dispersed_reference":batp,"bats":bats,"scored_bats":sum(v["status"]=="scored" for v in bats.values()),"identity_checks":checks,"max_identity_error":max_err,"scope":"Equal annual normalized ripe-fruit moments; no standing crop amount, monthly or local bat use. One landscape."}
    pathlib.Path("ips12b-report.json").write_text(json.dumps(out,indent=2,allow_nan=False))
    print("IPS12B_REPORT="+json.dumps(out,separators=(",",":"),allow_nan=False),flush=True)
if __name__=="__main__":main()
