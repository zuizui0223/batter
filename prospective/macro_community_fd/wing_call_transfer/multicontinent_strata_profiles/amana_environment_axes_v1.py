"""Original Amana site-held-out environment-axis analysis (frozen specification)."""
import hashlib, io, json, math, pathlib, re, sys
from collections import Counter, defaultdict

import numpy as np
import openpyxl
import requests

ROOT=pathlib.Path(__file__).resolve().parent
OUT=pathlib.Path("amana_environment_axes_v1");OUT.mkdir(exist_ok=True)
REPORT=OUT/"report.json"
SHA="a5ada47665050bf01eb8a915f23169c93d9d90a8ebf584d02140d8427f8c0a4a"
MD5="aaa617cb69ed98dbbd437ed852ef9807"
HABS=("forest","riverbank")
LAYERS=("ground","subcanopy","canopy")
EXCLUDE={"saccopteryx_son1","centronycteris_sp","large_eumopssp","cynomops_sp","diclidurus_son1"}
report={"status":"START","protocol_commit":"c2ecfa21eeb358fa4e2613ff2f9d3f4ab4646326","doi":"10.6084/m9.figshare.1466945.v1","source_sha256":SHA,"source_license":"CC BY 4.0","thresholds":[],"limits":["Previously inspected aggregate evidence; exploratory, not independent replication.","Habitat-specific site identifiers are not assumed paired across forest and riverbank.","Recorded pass composition is conditional on detections and effort, not true flight height or occurrence.","Habitat is a proxy for many environmental and observation processes; no local clutter/prey or calibrated detection measurements."]}
def require(x,msg):
    if not bool(x):raise ValueError(msg)
def save():
    REPORT.write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
def norm(x):
    return re.sub(r"[\s_]+","_",str(x).strip().lower())
def integer(x):
    require(isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x) and x>=0 and float(x).is_integer(),"invalid count/effort")
    return int(x)
def axes(c,e):
    c=np.asarray(c,float);e=np.asarray(e,float)
    require(c.shape==e.shape==(3,) and (c>=0).all() and (e>0).all(),"invalid axis input")
    l,m,h=np.log((c+.5)/e)
    return np.array([(h-l)/np.sqrt(2),(2*m-l-h)/np.sqrt(6)])
def balanced_weights(rows):
    require(set(r["hab"] for r in rows)==set(HABS),"missing habitat in weighting")
    sites={h:{r["site"] for r in rows if r["hab"]==h} for h in HABS}
    n=Counter(r["site"] for r in rows)
    w=np.array([1/(2*len(sites[r["hab"]])*n[r["site"]]) for r in rows])
    require(np.isclose(w.sum(),1,atol=1e-12),"weight sum")
    return w
def fit(tr,te,taxa,habitat):
    ix={t:i for i,t in enumerate(taxa)}
    def xmat(rows):
        a=np.zeros((len(rows),len(taxa)+int(habitat)))
        for i,r in enumerate(rows):
            a[i,ix[r["taxon"]]]=1
            if habitat:a[i,-1]=float(r["hab"]=="riverbank")
        return a
    x=xmat(tr);z=xmat(te);y=np.array([r["axis"] for r in tr])
    w=balanced_weights(tr)
    wx=x*np.sqrt(w[:,None]);wy=y*np.sqrt(w[:,None])
    beta,_,rank,_=np.linalg.lstsq(wx,wy,rcond=None)
    require(rank==x.shape[1],"rank-deficient weighted fit")
    require(np.max(np.abs(x.T@(w[:,None]*(x@beta-y))))<1e-9,"normal equations")
    return z@beta,beta[-1].tolist() if habitat else None
def self_test():
    # Axis invariance to equal scaling of stabilized rate vector.
    require(np.allclose(axes([0,0,0],[10,10,10]),0),"symmetric profile")
    require(np.allclose(axes([2,5,8],[10,20,40]),axes([2,5,8],[20,40,80])),"effort scale")
    require(axes([1,1,10],[10,10,10])[0]>0,"upper contrast")
    require(axes([1,10,1],[10,10,10])[1]>0,"middle contrast")
    toy=[]
    for h in HABS:
        for site in range(3):
            for t in ["a","b","c"]:
                v=float(ord(t)-ord("a"))
                toy.append({"site":(h,site),"hab":h,"taxon":t,"axis":[v+2*(h=="riverbank"),v-1*(h=="riverbank")]})
    held=("riverbank",2);tr=[r for r in toy if r["site"]!=held];te=[r for r in toy if r["site"]==held]
    p,b=fit(tr,te,["a","b","c"],True)
    require(np.allclose(p,np.array([r["axis"] for r in te]),atol=1e-10) and np.allclose(b,[2,-1]),"synthetic habitat fit")
    p0,_=fit(tr,te,["a","b","c"],False)
    require(np.mean((p0-p)**2)>0,"baseline comparison")
    print("AMANA_AXIS_SELF_TEST_OK",flush=True)
def source():
    r=requests.get("https://ndownloader.figshare.com/files/2153892",timeout=(15,40))
    r.raise_for_status();b=r.content
    require(len(b)==14070 and hashlib.md5(b).hexdigest()==MD5 and hashlib.sha256(b).hexdigest()==SHA,"source identity")
    w=openpyxl.load_workbook(io.BytesIO(b),data_only=True,read_only=True)
    require(tuple(w.sheetnames)==HABS,"sheet names")
    all_rows={};names={};effort_totals={}
    for h in HABS:
        rows=list(w[h].iter_rows(values_only=True))
        require(len(rows)==32 and tuple(rows[1][:4])==("Site","stratum","vegetation","recording minutes"),"sheet headers")
        require(len(rows[1])==(31 if h=="forest" else 32),"column count")
        labels=list(rows[1][4:]);keys=[norm(v) for v in labels]
        require(all(isinstance(v,str) and v.strip() for v in labels) and len(set(keys))==len(keys),"taxon column identity")
        names[h]=dict(zip(keys,labels))
        site_rows={}
        for row in rows[2:]:
            sid=integer(row[0]);layer=row[1]
            require(sid in range(1,11) and layer in LAYERS and row[2]==h,"site/stratum/vegetation")
            require((sid,layer) not in site_rows,"duplicate site-layer")
            eff=integer(row[3]);cs={k:integer(v) for k,v in zip(keys,row[4:],strict=True)}
            site_rows[(sid,layer)]={"effort":eff,"counts":cs}
        require(set(site_rows)=={(s,l) for s in range(1,11) for l in LAYERS},"site layer completeness")
        effort_totals[h]=sum(r["effort"] for r in site_rows.values())
        for sid in range(1,11):
            all_rows[(h,sid)]=[site_rows[(sid,l)] for l in LAYERS]
    w.close()
    require(effort_totals=={"forest":13243,"riverbank":12545},"effort total identity")
    common=sorted((set(names["forest"])&set(names["riverbank"]))-EXCLUDE)
    require(bool(common),"empty common taxon roster")
    report["source_audit"]={"sites":20,"site_layers":60,"effort_minutes_by_habitat":effort_totals,
        "common_taxa":common,"common_count":len(common),
        "source_labels":{h:{k:names[h][k] for k in common} for h in HABS},
        "excluded_complex_labels":sorted(EXCLUDE&(set(names["forest"])|set(names["riverbank"]))),
        "nonmatching_labels":{h:sorted(set(names[h])-set(names[HABS[1-HABS.index(h)]])) for h in HABS}}
    invalid=[];zero_rows=0;zero_with_pass=0;valid={}
    for site,rr in all_rows.items():
        z=[r for r in rr if r["effort"]==0]
        zero_rows+=len(z)
        zero_with_pass+=sum(sum(r["counts"].values())>0 for r in z)
        if z:invalid.append(site)
        else:valid[site]=rr
    report["effort_gate"]={"zero_effort_rows":zero_rows,"zero_effort_positive_pass_rows":zero_with_pass,"excluded_sites_by_habitat":{h:sum(s[0]==h for s in invalid) for h in HABS},"retained_sites_by_habitat":{h:sum(s[0]==h for s in valid) for h in HABS}}
    save()
    require(zero_with_pass==0,"positive pass at zero effort; source stop")
    return valid,common
def community(valid,common):
    vals=defaultdict(list);empty=0
    for site,rr in valid.items():
        c=[sum(r["counts"][t] for t in common) for r in rr];e=[r["effort"] for r in rr]
        empty+=sum(c)==0
        vals[site[0]].append(axes(c,e))
    d={"zero_total_sites":empty,"site_counts":{h:len(vals[h]) for h in HABS}}
    if empty:
        d["status"]="NO_MEAN_ZERO_TOTAL_SITE"
    else:
        a={h:np.mean(vals[h],axis=0) for h in HABS}
        d.update(status="DESCRIPTIVE",means={h:a[h].tolist() for h in HABS},riverbank_minus_forest=(a["riverbank"]-a["forest"]).tolist(),axis_order=["u","v"])
    return d
def eval_threshold(valid,common,cutoff):
    raw=[]
    for site,rr in valid.items():
        e=[r["effort"] for r in rr]
        for t in common:
            c=[r["counts"][t] for r in rr]
            if sum(c)>=cutoff:
                raw.append({"site":site,"hab":site[0],"taxon":t,"axis":axes(c,e).tolist()})
    support={t:{h:len({r["site"] for r in raw if r["taxon"]==t and r["hab"]==h}) for h in HABS} for t in common}
    taxa=[t for t in common if min(support[t].values())>=3]
    cohort=[r for r in raw if r["taxon"] in taxa]
    sites=sorted({r["site"] for r in cohort})
    site_counts={h:sum(s[0]==h for s in sites) for h in HABS}
    d={"cutoff":cutoff,"taxon_support":support,"eligible_taxa":taxa,"eligible_taxon_count":len(taxa),"scorable_sites_by_habitat":site_counts,"site_taxon_rows":len(cohort)}
    if len(taxa)<3 or min(site_counts.values())<5:
        return {**d,"status":"SUPPORT_STOP"}
    res=[]
    for held in sites:
        tr=[r for r in cohort if r["site"]!=held];te=[r for r in cohort if r["site"]==held]
        require(not ({r["site"] for r in tr}&{r["site"] for r in te}),"site leakage")
        for t in {r["taxon"] for r in te}:
            require(min(len({r["site"] for r in tr if r["taxon"]==t and r["hab"]==h}) for h in HABS)>=2,"training support")
        p0,_=fit(tr,te,taxa,False);p1,shift=fit(tr,te,taxa,True)
        y=np.asarray([r["axis"] for r in te])
        a=((y-p0)**2).mean(axis=0);b=((y-p1)**2).mean(axis=0)
        res.append({"habitat":held[0],"taxa":len(te),"base_mse":a.tolist(),"habitat_mse":b.tolist(),"gain":(a-b).tolist(),"shift":shift})
    def avg(rows,k,j):
        require(set(r["habitat"] for r in rows)==set(HABS),"missing habitat in score")
        return float(np.mean([np.mean([r[k][j] for r in rows if r["habitat"]==h]) for h in HABS]))
    results={}
    for j,name in enumerate(["u_vertical","v_middle"]):
        bg=avg(res,"base_mse",j);hg=avg(res,"habitat_mse",j);gain=avg(res,"gain",j)
        by_h={h:float(np.mean([r["gain"][j] for r in res if r["habitat"]==h])) for h in HABS}
        loo=[avg(res[:i]+res[i+1:],"gain",j) for i in range(len(res))]
        positives=sum(r["gain"][j]>0 for r in res)
        screen=gain>0 and all(v>0 for v in by_h.values()) and positives>=math.ceil(.6*len(res)) and min(loo)>0
        results[name]={"base_mse":bg,"habitat_mse":hg,"gain":gain,"relative_mse_reduction":gain/bg if bg>0 else None,"habitat_mean_gains":by_h,"positive_sites":positives,"total_sites":len(res),"leave_one_site_gain_range":[min(loo),max(loo)],"habitat_shift_range":[min(r["shift"][j] for r in res),max(r["shift"][j] for r in res)],"screen":screen}
    return {**d,"status":"COMPLETE_EXPLORATORY","axes":results,"site_scores_unkeyed":res}
def main():
    self_test()
    if "--self-test" in sys.argv:return
    save()
    try:
        valid,common=source()
        report["community"]=community(valid,common)
        for k in [5,10]:
            report["thresholds"].append(eval_threshold(valid,common,k));save()
        def robust(name):
            return all(t["status"]=="COMPLETE_EXPLORATORY" and t["axes"][name]["screen"] for t in report["thresholds"])
        report["decision"]={"middle_axis_robust_screen":robust("v_middle"),"vertical_axis_robust_screen":robust("u_vertical"),"independent_confirmation":False}
        report["status"]="COMPLETE_EXPLORATORY"
    except Exception as e:
        report.update(status="STOP",error=type(e).__name__+": "+str(e))
        save();print("AMANA_AXES_REPORT="+json.dumps(report,allow_nan=False),flush=True);raise
    save();print("AMANA_AXES_REPORT="+json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":
    main()
