import json,gzip,base64,math,pathlib,statistics
root=pathlib.Path(__file__).parent
D=json.loads(gzip.decompress(base64.b64decode((root/"CISTRONE_RESULT.json.gz.b64").read_text())))
S=json.loads((root/"CISTRONE_SUMMARY.json").read_text())
checks=0;maxerr=0.
def check(a,b,tol=1e-9):
 global checks,maxerr
 checks+=1
 if isinstance(a,(int,float)) and isinstance(b,(int,float)):
  e=abs(a-b)/max(1.,abs(a),abs(b));maxerr=max(maxerr,e)
  assert e<tol,(a,b,e)
 else:assert a==b,(a,b)
check(len(D["ledger"]),20)
for z in ["ground","canopy"]:
 for k in ["moth","diptera","all"]:
  check(sum(row["insect"][z][k] for row in D["ledger"]),D["margins"][z]["insect"][k])
 for k in D["margins"][z]["bat"]:
  check(sum(row["bat"][z][k] for row in D["ledger"]),D["margins"][z]["bat"][k])
check(sum(sum(v["bat"].values()) for v in D["margins"].values()),1301)
check(sum(v["insect"]["all"] for v in D["margins"].values()),1123)
def replay(z,other,h,lam):
 if z["status"]!="scored":return
 rr=z["ledgers"];mean=statistics.mean
 for v in rr:
  p=next(row for row in D["ledger"] if row["plot"]==v["plot"])
  u,l=p["insect"]["canopy"],p["insect"]["ground"]
  a,b=p["bat"]["canopy"],p["bat"]["ground"]
  bu,bl=a["Barbastella barbastellus"],b["Barbastella barbastellus"];pu,pl=a[other],b[other]
  check(v["nB"],bu+bl);check(v["nP"],pu+pl);check(v["x"] if "x" in v else v["observed"],bu);check(v["T"],bu+pu)
  C=math.log((u["moth"]+h)/(l["moth"]+h)*(l["diptera"]+h)/(u["diptera"]+h));check(v["X"]["C"],C)
  check(v["X"]["A"],math.log(u["all"]+l["all"]+2*h))
  check(v["X"]["L"],math.log((u["all"]+h)/(l["all"]+h)))
  check(v["X"]["S1"],u["open"]-l["open"]);check(v["X"]["S2"],(u["open"]+l["open"])/2)
  train=[t for t in rr if t["plot"]!=v["plot"]]
  check(len(train),len(rr)-1)
  for k,f in v["models"].items():
   coef=f["coef"];eta=coef["intercept"]
   for name,c in coef.items():
    if name=="intercept":continue
    vv=[row["X"][name] for row in train];sd=statistics.pstdev(vv)
    eta+=c*(v["X"][name]-mean(vv))/(sd if sd>1e-12 else 1.)
   check(eta,f["eta"])
   n,m,T=v["nB"],v["nP"],v["T"];xs=list(range(max(0,T-m),min(n,T)+1))
   weights=[math.comb(n,x)*math.comb(m,T-x)*math.exp((x-xs[0])*eta) for x in xs];Z=sum(weights)
   check(-math.log(weights[xs.index(v["observed"])]/Z),f["nll"])
   pred=sum(x*w for x,w in zip(xs,weights))/Z;check(pred,f["predicted_count"]);check(abs(pred-v["observed"]),f["abs_count_error"])
 for k,v in z["mean_scores"].items():
  check(mean(row["models"][k]["nll"] for row in rr),v["nll"]);check(mean(row["models"][k]["abs_count_error"] for row in rr),v["count_mae"])
 for k,v in z["comparisons"].items():
  a,b=v["base"],v["test"];d=[row["models"][a]["nll"]-row["models"][b]["nll"] for row in rr]
  check(mean(d),v["mean_gain"]);check(sum(x>1e-12 for x in d),v["wins"])
  ds=[mean(d[:j]+d[j+1:]) for j in range(len(d))]
  check(min(ds),v["min_delete"]);check(max(ds),v["max_delete"])
  check(sum(row["models"][b]["coef"].get("C",0)>0 for row in rr),v["positive_C_coef"])
for k,z in D["results"].items():
 check({j:v for j,v in z.items() if j!="ledgers"},S["results"][k])
 replay(z,"Pipistrellus pipistrellus",.25 if k=="h025" else 1. if k=="h1" else .5,.25 if k=="lambda025" else 4. if k=="lambda4" else 1.)
replay(D["secondary"],"Myotis cf mystacinus",.5,1.)
out={"checks":checks,"max_relative_discrepancy":maxerr,"primary_points":[[r["plot"],r["X"]["C"],r["observed_logOR"]] for r in D["results"]["primary"]["ledgers"]],"primary_C_standardized_coefficient_range":[min(r["models"]["T"]["coef"]["C"] for r in D["results"]["primary"]["ledgers"]),max(r["models"]["T"]["coef"]["C"] for r in D["results"]["primary"]["ledgers"])]}
print("READBACK="+json.dumps(out))
