"""IPS12: observed within-landscape seasonal complementarity; no SDM fit."""
import base64,collections,csv,gzip,hashlib,io,json,math,pathlib,zipfile
import numpy as np
from ips11b import workbook,PINS,records,norm,group,MONTHS,TARGET
OUT=pathlib.Path("ips12_output");OUT.mkdir(exist_ok=True)
def main():
    wb=workbook(PINS[0]);a=records(wb["data"]);wb.close()
    rows=[]
    for r in a:
        i=r["Tree identification"];s=norm(r["Scientific name"]);mo=norm(r["Month"]);y=r["Year"];c=r["Planting year"];v=r["Intensity of ripe fruits"]
        assert isinstance(i,int) and mo in MONTHS and isinstance(y,int) and isinstance(c,int)
        cy=y if mo in MONTHS[:4] else y-1
        assert cy in (2015,2016)
        if type(v) is int:assert 0<=v<=4
        else:assert v=="died";v=None
        rows.append(dict(id=i,s=s,cy=cy,mo=mo,c=c,v=v))
    ids=group(rows,lambda x:x["id"])
    assert len(rows)==18000 and len(ids)==750 and all(len(rr)==24 and len({(r["s"],r["c"]) for r in rr})==1 for rr in ids.values())
    expected={(y,m) for y in (2015,2016) for m in MONTHS}
    bad={i for i,rr in ids.items() if {(r["cy"],r["mo"]) for r in rr}!=expected}
    assert len(bad)==140
    valid=[r for r in rows if r["id"] not in bad]
    complete={i for i,rr in ids.items() if i not in bad and all(r["v"] is not None for r in rr)}
    raw=pathlib.Path("ips12_inputs/b58f.zip").read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        ledger=list(csv.DictReader(io.StringIO(z.read("resource_source_ledger.csv").decode("utf-8-sig"))))
    compact=gzip.decompress(base64.b64decode(pathlib.Path("ips12_inputs/input.b64").read_bytes()))
    assert hashlib.sha256(compact).hexdigest()=="22f9d5a1b53bb8338198421a2f6d1b5071759f2a649c75e411ba467a57350541"
    D=json.loads(compact);names=collections.defaultdict(set)
    for r in ledger:
        if r["status"]=="matched" and r["Interaction"]=="Frugivory" and r["accepted_id"] and r["accepted_name"]:
            names[r["accepted_id"]].add(norm(r["accepted_name"]))
    nmap={i:next(iter(names[str(p[0])])) for i,p in enumerate(D["plants"]) if len(names[str(p[0])])==1}
    diets={s:{nmap[i] for i,n in fs if i in nmap} for s,orig,matched,fs in D["species"] if s in TARGET}
    assert set(diets)==TARGET
    old=json.loads(pathlib.Path("ips12_inputs/ips11b.json").read_text())
    prior={(r["species"],r["cycle"],r["month"]):r for r in old["itu_monthly"]}
    audit={"prior_focus_checks":0,"max_prior_error":0.,"variance_identity_checks":0,"simulation_mean_checks":0,"max_mc_standard_errors":0.}
    allmonthly=[];arms={}
    for arm in ["complete24","living"]:
        rr=[r for r in valid if r["v"] is not None and (arm=="living" or r["id"] in complete)]
        species=sorted({r["s"] for r in valid});lookup=group(rr,lambda r:(r["s"],r["cy"],r["mo"]))
        profiles={};support={}
        for s in species:
            cell=[lookup.get((s,y,m),[]) for y in (2015,2016) for m in MONTHS]
            counts=[len(c) for c in cell];eligible=min(counts)>=5
            support[s]={"min_n":min(counts),"max_n":max(counts),"eligible":eligible,"observations":sum(counts)}
            if not eligible:continue
            f=[];z=[]
            for idx,c in enumerate(cell):
                vs=np.array([r["v"] for r in c]);f.append(float(np.mean(vs>0)));z.append(float(np.mean(vs)/4))
                y=2015+idx//12;m=MONTHS[idx%12]
                allmonthly.append({"arm":arm,"species":s,"cycle":y,"month":m,"n":len(c),"ripe_fraction":f[-1],"fournier_normalized":z[-1]})
                if (s,y,m) in prior:
                    o=prior[s,y,m]
                    for v,w in [(len(c),o["n"]),(f[-1],o["fraction"]),(z[-1],o["mean_fournier"]/4)]:
                        diff=abs(v-w);assert diff<1e-10;audit["prior_focus_checks"]+=1;audit["max_prior_error"]=max(audit["max_prior_error"],diff)
            profiles[s]=np.array([f,z]).reshape(2,2,12)
        rng=np.random.default_rng(81712)
        offsets={s:rng.integers(0,12,4999) for s in sorted(profiles)}
        def stat(x):
            mu=float(x.mean())
            return {"mean":mu,"zero_months":int(np.sum(x==0)),"minimum":float(x.min()),"min_mean":float(x.min()/mu) if mu>0 else None,"cv2":float(x.var()/mu**2) if mu>0 else None}
        def portfolio(label,ss):
            ss=sorted(ss);out={"labels":ss,"n":len(ss)}
            if not ss:return {**out,"status":"no_matching_food"}
            X=np.stack([profiles[s] for s in ss]);act=[s for i,s in enumerate(ss) if np.all(X[i,0].sum(axis=-1)>0)]
            out["active_both_years"]=act
            out["active_any"]=sum(bool(X[i,0].sum()>0) for i in range(len(ss)))
            out["status"]="scored" if len(act)>=2 else "complementarity_support_stop"
            out["metrics"]={}
            for mi,m in enumerate(["ripe_fraction","fournier_normalized"]):
                vv=[]
                for yi in range(2):
                    xx=X[:,mi,yi,:];pool=xx.mean(axis=0);base=stat(pool);mu=xx.mean(axis=1)
                    top=int(np.argmax(mu));dominant=stat(xx[top]);rem=np.delete(xx,top,axis=0).sum(axis=0)/len(ss)
                    row={"cycle":2015+yi,"portfolio":base,"dominant_name":ss[top],"dominant":dominant,
                         "remove_dominant":stat(rem),"annual_share_retained":float(rem.mean()/pool.mean()) if pool.mean()>0 else None}
                    if len(act)>=2:
                        exp=float(xx.var(axis=1).sum()/mu.sum()**2);cv=base["cv2"]
                        cov=float((xx.sum(axis=0).var()-xx.var(axis=1).sum())/mu.sum()**2)
                        assert abs(cv-exp-cov)<1e-10;audit["variance_identity_checks"]+=1
                        rot=np.stack([x[(np.arange(12)[None,:]+offsets[s][:,None])%12] for s,x in zip(ss,xx)]).mean(axis=0)
                        null=rot.var(axis=1)/pool.mean()**2
                        mn=float(null.mean());se=float(null.std()/math.sqrt(len(null)));diff=abs(mn-exp)
                        assert diff<=5*se+1e-10;audit["simulation_mean_checks"]+=1
                        audit["max_mc_standard_errors"]=max(audit["max_mc_standard_errors"],diff/se if se>1e-12 else 0)
                        row.update(expected_cv2=exp,observed_cv2=cv,covariance_component=cov,reduction_vs_independent=1-cv/exp if exp>0 else None,
                                   rotation_mean=mn,rotation_mcse=se,rotation_lower_fraction=float((1+np.sum(null<=cv+1e-12))/(len(null)+1)))
                    vv.append(row)
                out["metrics"][m]=vv
            out["both_metrics_both_years_below_phase_reference"]=bool(len(act)>=2 and all(r["observed_cv2"]<r["expected_cv2"] for v in out["metrics"].values() for r in v))
            return out
        bats={}
        for s,food in sorted(diets.items()):
            ss=sorted(food&set(profiles));v=portfolio(s,ss);v["documented_food_labels"]=len(food);v["coverage"]=len(ss)/len(food) if food else None
            if len(v.get("active_both_years",[]))>=2:v["active_only_sensitivity"]=portfolio(s,v["active_both_years"])
            bats[s]=v
        arms[arm]={"observations":len(rr),"trees":len({r["id"] for r in rr}),"eligible_plants":len(profiles),"plant_support":support,"bats":bats,"all_plants_reference":portfolio("all",list(profiles))}
    report={"protocol":"2b9d654f4151f08361d7acbc23c0942d5812b82a","status":"complete_observed_portfolios_not_height","source_rows":len(rows),"source_trees":len(ids),"excluded_date_trees":len(bad),"retained_trees":len(ids)-len(bad),"complete24_trees":len(complete),"arms":arms,"audit":audit,"scope":"One restoration landscape, equal species per-tree ripe index, documented food not observed local diets; no height or realized compensation."}
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    with (OUT/"monthly.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(allmonthly[0]));w.writeheader();w.writerows(allmonthly)
    print("IPS12_REPORT="+json.dumps(report,separators=(",",":"),allow_nan=False),flush=True)
if __name__=="__main__":main()
