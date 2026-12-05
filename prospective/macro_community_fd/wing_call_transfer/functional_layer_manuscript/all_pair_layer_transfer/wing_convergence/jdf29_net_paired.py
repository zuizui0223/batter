"""Paired conditional observation contrast, separate from ecological height SDM."""
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
import datetime as dt
import csv, hashlib, io, json, math, sys, urllib.request, zipfile
import numpy as np
from openpyxl import load_workbook
HERE=Path(__file__).resolve().parent
OUT=Path("jdf29_net_paired");OUT.mkdir(exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
norm=lambda s:"_".join(str(s).strip().casefold().split())
gear=lambda s:str(s).strip().casefold()
def date(x):
    if isinstance(x,(dt.date,dt.datetime)):return x.strftime("%Y-%m-%d")
    return dt.datetime.strptime(str(x).strip(),"%d/%m/%Y").strftime("%Y-%m-%d")
b=Path(sys.argv[1]).read_bytes()
assert sha(b)=="424299938b3751aa2d304112e6d4b41e504a3cb2100147b3ec9e65dcdf37120f"
with zipfile.ZipFile(io.BytesIO(b)) as z:
    assert z.testzip() is None
    def member(name,digest):
        m=[n for n in z.namelist() if Path(n).name==name];assert len(m)==1
        v=z.read(m[0]);assert sha(v)==digest;return v
    netsraw=member("Nets.xlsx","358806e7045229b0ab5d4d55c2ddc7ba9ccf904232399e8b617db97f1c011339")
    spr=member("Species.xlsx","111ede615fc8ecb3e27b7e08a5b28097c44558e9d80081c320a68e611392d28e")
def table(raw,sheet):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:assert z.testzip() is None
    w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    a=[r for r in w[sheet].values if any(x is not None for x in r)]
    return [dict(zip(a[0],r)) for r in a[1:]]
nn=table(netsraw,"Data");ss=table(spr,"Species list")
assert len(nn)==52 and len(ss)==224
ng=defaultdict(list);sg=defaultdict(list)
for r in nn:ng[int(r["Block"])].append(r)
for r in ss:sg[int(r["Block"])].append(r)
assert set(ng)==set(sg) and len(ng)==26
ok={};bad={};allcounts=defaultdict(Counter)
for r in ss:allcounts[gear(r["Net type"])][norm(r["Species"])]+=1
assert set(allcounts)=={"regular","monofilament"}
assert sum(allcounts["regular"].values())==93 and sum(allcounts["monofilament"].values())==131
for k in sorted(ng):
    n=ng[k];s=sg[k];reason=[];g={gear(r["Net"]):r for r in n}
    if len(n)!=2 or set(g)!={"regular","monofilament"}:reason.append("net_pair")
    if len({date(r["Date"]) for r in n+s})!=1:reason.append("date_mismatch")
    if len({r["Day"] for r in n})!=1:reason.append("day_mismatch")
    if len({r["Habitat"] for r in n})!=1:reason.append("habitat_mismatch")
    for r in n:
        e=float(r["Sampling_effort"])
        if e<=0 or not math.isclose(e,float(r["Length"])*float(r["Height"])*float(r["Hours"]),rel_tol=1e-12):reason.append("effort_mismatch")
        if int(r["Nind"])!=sum(gear(x["Net type"])==gear(r["Net"]) for x in s):reason.append("count_mismatch_"+gear(r["Net"]))
    if any(gear(r["Net type"]) not in g for r in s):reason.append("unknown_gear")
    if reason:
        bad[k]={"reason":reason,"net_counts":{gear(r["Net"]):int(r["Nind"]) for r in n},"specimen_counts":dict(Counter(gear(r["Net type"]) for r in s))}
    else:
        c={t:Counter(norm(r["Species"]) for r in s if gear(r["Net type"])==t) for t in g}
        ok[k]={"date":date(n[0]["Date"]),"habitat":str(n[0]["Habitat"]),"effort":{t:float(r["Sampling_effort"]) for t,r in g.items()},"counts":c}
paper=[
("Artibeus jamaicensis",10,26),("Artibeus lituratus",3,3),("Carollia castanea",8,13),("Carollia perspicillata",27,23),("Carollia sowelli",9,6),("Chiroderma villosum",3,0),("Dermanura watsoni",17,21),("Desmodus rotundus",1,0),("Glossophaga soricina",1,7),("Hylonycteris underwoodi",0,1),("Lonchophylla concava",0,1),("Lophostoma brasiliense",0,2),("Micronycteris hirsuta",0,2),("Micronycteris microtis",1,2),("Micronycteris minuta",0,1),("Micronycteris schmidtorum",0,1),("Myotis riparius",3,0),("Peropteryx kappleri",0,1),("Platyrrhinus helleri",0,4),("Saccopteryx bilineata",1,3),("Saccopteryx leptura",0,2),("Thyroptera tricolor",0,1),("Trinycteris nicefori",1,0),("Uroderma bilobatum",5,5)]
assert len(paper)==24 and sum(x[1] for x in paper)==90 and sum(x[2] for x in paper)==125
pc={t:Counter({norm(r[0]):r[i] for r in paper if r[i]>0}) for t,i in [("regular",1),("monofilament",2)]}
pools={t:Counter() for t in allcounts}
for r in ok.values():
    for t,c in r["counts"].items():pools[t].update(c)
R=json.loads((HERE/"JDF29_RESULT_20261205.json").read_text())
I=json.loads((HERE/"JDF29_INPUT_20261205.json").read_text())
trait={r["species"]:r for r in I["traits"]}
names=R["full"]["species"];assert len(names)==29 and set(names)==set(trait)
A=np.array([R["full"]["scaled"][s] for s in names])
X=np.array([[math.log(trait[s]["FL"]),math.log(trait[s]["PF"]),math.log(trait[s]["AR"]),math.log(trait[s]["LD3"]/trait[s]["FL"]),math.log(trait[s]["LD5"]/trait[s]["FL"])] for s in names])
assert np.max(abs((X-X.mean(0))/X.std(0)-A))<1e-10
joint={s:A[i,[1,3,4]] for i,s in enumerate(names)}
o={"status":"COMPLETE_ARCHIVE_DIAGNOSTIC_NOT_VERTICAL_VALIDATION","source_archive_sha256":sha(b),"raw_counts":allcounts,"paper_counts":pc,"net_count_totals":dict(Counter({t:sum(int(r["Nind"]) for r in nn if gear(r["Net"])==t) for t in allcounts})),"archive_paper_differences":{s:{t:allcounts[t][s]-pc[t][s] for t in pc} for s in sorted(set().union(*[set(v) for v in allcounts.values()],*[set(v) for v in pc.values()])) if any(allcounts[t][s]!=pc[t][s] for t in pc)},"valid_blocks":len(ok),"invalid_blocks":bad,"valid_counts":pools,"pair_days":len({r["date"] for r in ok.values()}),"traits":{"JDF29":29}}
# Broader PF source: optional exact same original version, never inferred.
try:
    url="https://datadryad.org/api/v2/versions/101745/download"
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public-data verification","Accept":"*/*"}),timeout=40) as r:
        bb=r.read(30*1024**2+1);assert len(bb)<=30*1024**2
    with zipfile.ZipFile(io.BytesIO(bb)) as z:
        assert sum(x.file_size for x in z.infolist())<50*1024**2 and z.testzip() is None
        m=[n for n in z.namelist() if Path(n).name=="conenna_et_al_2021_trait_data_csv.csv"];assert len(m)==1
        raw=z.read(m[0]);assert sha(raw)=="5c21f59c45b970047edf040a9702cbdf72c8cf5a5aa8c4f3da62d41e19826023"
    txt=raw.decode("utf-8-sig");rr=list(csv.DictReader(io.StringIO(txt),dialect=csv.Sniffer().sniff(txt[:10000],delimiters=",;\t")))
    by=defaultdict(list)
    for r in rr:by[norm(r["Binomial2019"])].append(r)
    broad0={}
    for s in sorted(set().union(*[set(v) for v in allcounts.values()])):
        if len(by[s])!=1:continue
        try:v=float(by[s][0]["peak.f"])
        except (ValueError,TypeError):continue
        if v>0 and math.isfinite(v):broad0[s]=v
    assert len(broad0)>=2
    vv=np.log(list(broad0.values()))
    broad={s:np.array([(math.log(v)-vv.mean())/vv.std()]) for s,v in broad0.items()}
    o["traits"]["broadPF"]={"archive_sha256":sha(bb),"file_sha256":sha(raw),"PF_kHz":broad0}
except Exception as e:
    broad={};o["traits"]["broadPF_stop"]=type(e).__name__+": "+str(e)[:200]
# Exact normalized FD and conditional null.
audit={"rao_checks":0,"rao_max":0.0,"small_exact_checks":0,"small_exact_max":0.0}
def moments(a,b,x):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float);n=a+b;N=n.sum();M=a.sum();Q=b.sum()
    if min(M,Q)<=0 or N<=1:return None
    u=n/N;w=M/N;mu=u@x
    v=np.sum(u[:,None]*(x-mu)**2)
    if v<=1e-12:return None
    d=a@x/M-b@x/Q
    F=w*(1-w)*float(d@d)/v
    D=((x[:,None,:]-x[None,:,:])**2).sum(2)
    g=u@D@u;ua=a/M;ub=b/Q
    check=1-(w*(ua@D@ua)+(1-w)*(ub@D@ub))/g
    audit["rao_checks"]+=1;audit["rao_max"]=max(audit["rao_max"],abs(check-F))
    assert -1e-9<=F<=1+1e-9
    return {"beta_fraction":float(F),"null_fraction":float(1/(N-1)),"excess_fraction":float(F-1/(N-1)),"mean_difference":[float(v) for v in d],"N":int(N),"mono":int(M),"regular":int(Q),"species":int((n>0).sum())}
# Independent small finite population enumeration: exact conditional expectation.
for x in [np.array([[0.],[1.],[2.],[3.]]),np.array([[0.,1.],[1.,1.],[1.,2.],[3.,4.],[3.,4.]])]:
    for M in range(1,len(x)):
        z=[]
        for ii in combinations(range(len(x)),M):
            a=np.zeros(len(x));a[list(ii)]=1
            z.append(moments(a,1-a,x)["beta_fraction"])
        audit["small_exact_checks"]+=1
        audit["small_exact_max"]=max(audit["small_exact_max"],abs(np.mean(z)-1/(len(x)-1)))
def summarize(v):
    return {"mean":float(np.mean(v)),"median":float(np.median(v)),"positive":int(np.sum(np.array(v)>1e-12)),"negative":int(np.sum(np.array(v)<-1e-12)),"zero":int(np.sum(abs(np.array(v))<=1e-12))}
def eligible(c,tr,cut):
    return sorted(s for s in tr if sum(c[t][s] for t in c)>=cut)
def cov(c,spp):
    return {t:{"all":sum(v.values()),"matched":sum(v[s] for s in spp),"matched_positive_species":sum(v[s]>0 for s in spp)} for t,v in c.items()}
def pooled(c,tr,dom,cut):
    spp=eligible(c,tr,cut)
    a=[c["monofilament"][s] for s in spp];b=[c["regular"][s] for s in spp]
    x=np.array([tr[s] for s in spp])
    return {"species":spp,"coverage":cov(c,spp),"domains":{d:moments(a,b,x[:,ii]) for d,ii in dom.items()} if len(spp)>=2 else {}}
def paired(tr,dom,cut):
    spp=eligible(pools,tr,cut)
    blocks=[]
    rng=np.random.default_rng(20261205+cut+len(tr))
    sims=defaultdict(list);fields=[]
    for k,r in ok.items():
        a0=r["counts"]["monofilament"];b0=r["counts"]["regular"];ns=[s for s in spp if a0[s]+b0[s]>0]
        if len(ns)<2:continue
        a=np.array([a0[s] for s in ns]);b=np.array([b0[s] for s in ns]);n=a+b
        x=np.array([tr[s] for s in ns])
        ms={d:moments(a,b,x[:,ii]) for d,ii in dom.items()}
        # Same block support across domains; all retained domains have positive variance.
        if not all(v is not None for v in ms.values()):continue
        N=int(n.sum());M=int(a.sum());w=M/N
        c=rng.multivariate_hypergeometric(n,M,size=9999)
        z=(c@x)/M-((n[None,:]-c)@x)/(N-M)
        for d,ii in dom.items():
            xx=x[:,ii];mu=(n/N)@xx
            vv=np.sum((n/N)[:,None]*(xx-mu)**2)
            fd=w*(1-w)*np.sum(z[:,ii]**2,axis=1)/vv
            assert np.isfinite(fd).all()
            sims[d+"_excess"].append(fd-1/(N-1))
            if d=="acoustic":sims["signed_PF"].append(z[:,ii][:,0])
        vals={d+"_excess":v["excess_fraction"] for d,v in ms.items()}
        vals["signed_PF"]=ms["acoustic"]["mean_difference"][0]
        fields.append(vals)
        blocks.append({"block":k,"date":r["date"],"habitat":r["habitat"],"species":ns,"net_counts":{"mono":a.tolist(),"regular":b.tolist()},"domains":ms})
    if not blocks:return {"species":spp,"coverage":cov(pools,spp),"blocks":0}
    days=sorted({r["date"] for r in blocks})
    weights=np.array([1/len(days)/sum(y["date"]==r["date"] for y in blocks) for r in blocks]);assert abs(weights.sum()-1)<1e-12
    out={"species":spp,"coverage":cov(pools,spp),"blocks":len(blocks),"days":len(days),"per_block":blocks,"effects":{}}
    for d in fields[0]:
        v=np.array([r[d] for r in fields]);obs=float(weights@v);sim=weights@np.stack(sims[d])
        ds=[float(np.mean(v[[r["date"]==day for r in blocks]])) for day in days]
        loo=[float(np.mean([x for i,x in enumerate(ds) if i!=j])) for j in range(len(ds))] if len(ds)>1 else []
        out["effects"][d]={"equal_day_mean":obs,"block_summary":summarize(v),"day_summary":summarize(ds),"delete_one_day_range":[min(loo),max(loo)] if loo else None,"reference_quantiles":np.quantile(sim,[.025,.5,.975]).tolist(),"reference_upper_tail_fraction":float((1+np.sum(sim>=obs))/(len(sim)+1)),"reference_lower_tail_fraction":float((1+np.sum(sim<=obs))/(len(sim)+1))}
    return out
o["results"]={}
for label,tr,dom in [("JDF29",joint,{"acoustic":[0],"skeletal":[1,2]}),("broader_PF",broad,{"acoustic":[0]})]:
    if len(tr)<2:continue
    for cut in (1,5):
        o["results"][label+"_"+str(cut)]={"paired":paired(tr,dom,cut),"pooled_valid":pooled(pools,tr,dom,cut),"pooled_archive":pooled(allcounts,tr,dom,cut),"pooled_paper":pooled(pc,tr,dom,cut)}
o["audit"]=audit
assert audit["rao_max"]<1e-10 and audit["small_exact_max"]<1e-12
(OUT/"result.json").write_text(json.dumps(o,indent=2,allow_nan=False))
# Compact log omits long per-block tables, retains all coverage and outcomes.
brief={**o}
brief["results"]={k:{**v,"paired":{a:b for a,b in v["paired"].items() if a!="per_block"}} for k,v in o["results"].items()}
print("JDF29_NET_PAIRED_RESULT",json.dumps(brief,allow_nan=False),flush=True)
