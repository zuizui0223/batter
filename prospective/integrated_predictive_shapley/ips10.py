"""IPS10 exact conditional measurement-design ranking; no ecological fit."""
import base64,csv,gzip,hashlib,io,itertools,json,math,zipfile
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import numpy as np
from ips9 import read,csvrows,group,logit,bound as original_bound

OUT=Path("ips10_output"); OUT.mkdir(exist_ok=True)
TOL=1e-10
AUD={"interval_checks":0,"nesting_checks":0,"replay_checks":0,"dense_grid_checks":0,"max_grid_minus_exact":0.0,"max_exact_minus_grid":0.0,"new_sign_opposite_baseline":0}
@lru_cache(None)
def mx(n,m,s,x,y,known_a,known_b,t,a):
    # n,m: all labels; s,x,y: unmeasured shared,A-only,B-only counts.
    b=1-a
    c=s/n; d=s/m
    oa=(known_a*t+x*b)/n
    ob=(known_b*t+y*a)/m
    def f(u):
        A=c*u+oa; B=d*u+ob
        assert 0<A<1 and 0<B<1
        return math.log(A/(1-A))-math.log(B/(1-B))
    coeff=[c*d*(c-d),2*c*d*(oa-ob),c*ob*(1-ob)-d*oa*(1-oa)]
    cand=[a,b]
    nz=[i for i,v in enumerate(coeff) if abs(v)>1e-14]
    if nz:
        for r in np.roots(coeff[nz[0]:]):
            if abs(r.imag)<1e-9 and a<=r.real<=b:
                cand.append(float(r.real))
    exact=max(f(u) for u in cand)
    if s:
        grid=np.linspace(a,b,1001)
        A=c*grid+oa; B=d*grid+ob
        g=float(np.max(np.log(A/(1-A))-np.log(B/(1-B))))
        AUD["dense_grid_checks"]+=len(grid)
        AUD["max_grid_minus_exact"]=max(AUD["max_grid_minus_exact"],g-exact)
        AUD["max_exact_minus_grid"]=max(AUD["max_exact_minus_grid"],exact-g)
        assert g<=exact+1e-8
    return exact

@lru_cache(None)
def interval(n,m,s,ks,kx,ky,t,a):
    # Known shared and exclusive labels all fixed at t in this scenario.
    assert 0<=ks<=s and 0<=kx<=n-s and 0<=ky<=m-s
    u=s-ks; x=n-s-kx; y=m-s-ky
    ka=ks+kx; kb=ks+ky
    hi=mx(n,m,u,x,y,ka,kb,t,a)
    lo=-mx(m,n,u,y,x,kb,ka,t,a)
    b=original_bound(n,m,s,a)
    assert lo<=hi+1e-12 and lo>=-b-1e-9 and hi<=b+1e-9
    AUD["interval_checks"]+=1
    if not (ks or kx or ky):
        assert abs(lo+b)<1e-9 and abs(hi-b)<1e-9
        AUD["replay_checks"]+=1
    if ka==n and kb==m:
        assert abs(lo)<1e-9 and abs(hi)<1e-9
    return lo,hi

def resolved(ds,lo,hi,sensory):
    # Strict sign after conditioning; can be opposite the original d.
    neg=int(np.searchsorted(ds,-TOL-hi-sensory,side="left"))
    pos=len(ds)-int(np.searchsorted(ds,TOL-lo+sensory,side="right"))
    assert neg+pos<=len(ds)
    return neg+pos

def name_provenance(D):
    b=Path("ips10_inputs/b58f.zip").read_bytes()
    assert hashlib.sha256(b).hexdigest()=="467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        a=csvrows(z.read("resource_source_ledger.csv"))
    names=defaultdict(set); accepted=defaultdict(set)
    fields=list(a[0])
    possible=[k for k in ["accepted_name","accepted_plant_name","accepted_scientific_name","accepted_species","plant_accepted_name","accepted_taxon_name","wcvp_accepted_name"] if k in fields]
    for r in a:
        if r.get("status")=="matched" and r.get("Interaction")=="Frugivory" and r.get("accepted_id"):
            i=r["accepted_id"]; names[i].add(r["plant"])
            for key in possible:
                if r.get(key): accepted[i].add(r[key])
    out={}
    for i,plant in enumerate(D["plants"]):
        ident=str(plant[0]); assert names[ident]
        labs=sorted(names[ident]); acc=sorted(accepted[ident])
        out[i]={"id":ident,"name":acc[0] if len(acc)==1 else (labs[0] if len(labs)==1 else " / ".join(labs)),
                "name_type":"accepted_field" if len(acc)==1 else "literal_documented_name(s)","literal_names":labs}
    return out,fields,possible

def main():
    H=csvrows(read("H.csv")); S=csvrows(read("species.csv")); PM={int(r["parent"]):r for r in csvrows(read("parents.csv"))}
    summ=json.loads(read("summary.json")); raw=gzip.decompress(base64.b64decode(read("input.b64")))
    assert hashlib.sha256(raw).hexdigest()=="22f9d5a1b53bb8338198421a2f6d1b5071759f2a649c75e411ba467a57350541"
    D=json.loads(raw); M={r["species"]:r for r in S}; P=group(H,lambda r:int(r["parent"])); AP=dict(D["parents"]); plants=D["plants"]
    labels,ledger_fields,accepted_fields=name_provenance(D)
    hull=np.array(summ["hull"]); dh=np.roll(hull,-1,axis=0)-hull
    def inside(r):
        v=np.array([float(r["canopy"]),float(r["profile"])])-hull
        return np.all(dh[:,0]*v[:,1]-dh[:,1]*v[:,0]>=-1e-8)
    cells=[r for r in csvrows(gzip.decompress(read("env.gz"))) if inside(r) and int(r["parent_row"])*360+int(r["parent_col"]) in P and len(P[int(r["parent_row"])*360+int(r["parent_col"])])>=2]
    bp=group(cells,lambda r:int(r["parent_row"])*360+int(r["parent_col"]))
    assert len(bp)==491 and len(cells)==18639
    diet={s:{f for f,n in fs} for s,orig,matched,fs in D["species"] if s in M and float(M[s]["plant_fraction"])>=.5 and orig and matched/orig+1e-12>=.8 and len(fs)>=3}
    assert len(diet)==9
    env=summ["refEnvironment"]
    def eta(rows,sp):
        c=np.array([(float(r["canopy"])-env["canopy"]["mean"])/env["canopy"]["sd"] for r in rows])
        p=np.array([(float(r["profile"])-env["profile"]["mean"])/env["profile"]["sd"] for r in rows])
        al=np.array([float(M[s]["alpha"]) for s in sp])
        bc=np.array([sum(float(M[s][k+"_canopy"]) for k in ["ARreported","PFreported","plant"]) for s in sp])
        bv=np.array([sum(float(M[s][k+"_profile"]) for k in ["ARreported","PFreported","plant"]) for s in sp])
        return al[None,:]+c[:,None]*bc[None,:]+p[:,None]*bv[None,:]
    panel=[]
    for parent,rows in bp.items():
        ar=AP[parent]
        if ar<0: continue
        sp=[r["species"] for r in P[parent] if r["species"] in diet]
        if len(sp)<5: continue
        foods=[{f for f in diet[s] if plants[f][1]&(1<<ar)} for s in sp]
        if not any(foods[i]&foods[j] for i,j in itertools.combinations(range(len(sp)),2)): continue
        z=eta(rows,sp); ps=[]
        for i,j in itertools.combinations(range(len(sp)),2):
            A,B=foods[i],foods[j]
            if A and B:
                ps.append((A&B,A-B,B-A,np.sort(z[:,i]-z[:,j])))
        panel.append({"parent":parent,"area":D["areas"][ar],"cells":len(rows),"pairs":ps,"denom":len(rows)*len(ps)})
    assert len(panel)==475 and sum(p["cells"] for p in panel)==18337 and sum(p["denom"] for p in panel)==570178
    area_indices=group(list(range(len(panel))),lambda i:panel[i]["area"])
    area_weight=np.array([1/(len(area_indices)*len(area_indices[p["area"]])) for p in panel])
    assert abs(area_weight.sum()-1)<1e-12
    def settings(a,k):
        sensory=2*math.log(k)
        vals=[a,.5,1-a]
        # Gains across all pair-cells per parent; zero where no label or no gain.
        G=np.zeros((len(panel),len(plants),3))
        F=np.zeros((len(panel),len(plants)))
        raw_touched=np.zeros(len(plants),dtype=np.int64)
        presence=np.zeros((len(panel),len(plants)),dtype=bool)
        baseline=np.zeros(len(panel))
        baseline_counts=0
        for pi,p in enumerate(panel):
            d=p["denom"]
            for S,A,B,ds in p["pairs"]:
                n=len(S)+len(A);m=len(S)+len(B);s=len(S)
                lo,hi=interval(n,m,s,0,0,0,.5,a)
                r0=resolved(ds,lo,hi,sensory); amb=len(ds)-r0
                baseline[pi]+=r0/d;baseline_counts+=r0
                for fs,ks,kx,ky in [(S,1,0,0),(A,0,1,0),(B,0,0,1)]:
                    if not fs:continue
                    ids=sorted(fs);presence[pi,ids]=True
                    F[pi,ids]+=amb/d;raw_touched[ids]+=amb
                    if amb==0:continue
                    for ti,t in enumerate(vals):
                        l,h=interval(n,m,s,ks,kx,ky,t,a)
                        r=resolved(ds,l,h,sensory)
                        assert r>=r0
                        AUD["nesting_checks"]+=1
                        G[pi,ids,ti]+=(r-r0)/d
        return {"a":a,"k":k,"vals":vals,"G":G,"F":F,"presence":presence,"raw":raw_touched,"base":baseline,"base_counts":baseline_counts}

    arms=[settings(.25,1.),settings(.1,1.),settings(.25,1.5)]
    assert abs(float(arms[0]["base"].mean())-.4122581118143858)<1e-9 and arms[0]["base_counts"]==230267
    assert abs(float(arms[1]["base"].mean())-.09886558661539242)<1e-9
    assert abs(float(arms[2]["base"].mean())-.21798328074996098)<1e-9
    AUD["replay_checks"]+=3
    primary=arms[0]; g=primary["G"].mean(axis=0).mean(axis=1); f=primary["F"].mean(axis=0)
    eligible=[i for i in range(len(plants)) if primary["presence"][:,i].any()]
    order=sorted(eligible,key=lambda i:(-g[i],labels[i]["id"]))
    frequency=sorted(eligible,key=lambda i:(-f[i],labels[i]["id"]))
    rank={v:i+1 for i,v in enumerate(order)}
    freq_rank={v:i+1 for i,v in enumerate(frequency)}
    out=[]
    def plant_record(i):
        rec={"rank":rank[i],"frequency_rank":freq_rank[i],"plant_id":labels[i]["id"],"name":labels[i]["name"],"name_type":labels[i]["name_type"],"literal_names":labels[i]["literal_names"],
            "parents":int(primary["presence"][:,i].sum()),"areas":sum(bool(primary["presence"][idx,i].any()) for idx in area_indices.values()),"ambiguous_touched_raw":int(primary["raw"][i]),"weighted_ambiguous_touched":float(f[i]),"arms":[]}
        for arm in arms:
            gg=arm["G"][:,i,:].mean(axis=0)
            aa=area_weight@arm["G"][:,i,:]
            ff=float(arm["F"][:,i].mean())
            rec["arms"].append({"a":arm["a"],"k":arm["k"],"gains":[float(x) for x in gg],"score":float(gg.mean()),"equal_area_score":float(aa.mean()),"conditional_touched_score":float(gg.mean()/ff) if ff>0 else None})
        return rec
    out=[plant_record(i) for i in order]
    portfolios=[]
    for arm in arms:
        a=arm["a"];sensory=2*math.log(arm["k"]); vals=arm["vals"]
        for name,ranking in [("information",order),("frequency",frequency)]:
            for budget in [1,3,5,10]:
                chosen=set(ranking[:budget])
                # Only scalar fixed-value scenarios, not a joint probability model.
                parent_g=np.zeros((len(panel),3))
                for pi,p in enumerate(panel):
                    for S,A,B,ds in p["pairs"]:
                        n=len(S)+len(A);m=len(S)+len(B);s=len(S)
                        ks=len(S&chosen);kx=len(A&chosen);ky=len(B&chosen)
                        if not (ks or kx or ky):continue
                        lo,hi=interval(n,m,s,0,0,0,.5,a)
                        r0=resolved(ds,lo,hi,sensory)
                        for ti,t in enumerate(vals):
                            l,h=interval(n,m,s,ks,kx,ky,t,a)
                            r=resolved(ds,l,h,sensory); assert r>=r0
                            AUD["nesting_checks"]+=1
                            parent_g[pi,ti]+=(r-r0)/p["denom"]
                gain=parent_g.mean(axis=0); score=float(gain.mean())
                if budget==1:
                    assert np.max(np.abs(parent_g-arm["G"][:,ranking[0],:]))<1e-10
                    AUD["replay_checks"]+=1
                prev=next((r for r in reversed(portfolios) if r["a"]==a and r["k"]==arm["k"] and r["ranking"]==name),None)
                if prev:
                    assert np.all(gain>=np.array(prev["gains"])-1e-12)
                    AUD["nesting_checks"]+=3
                portfolios.append({"a":a,"k":arm["k"],"ranking":name,"budget":budget,
                    "plant_ids":[labels[i]["id"] for i in ranking[:budget]],"names":[labels[i]["name"] for i in ranking[:budget]],
                    "baseline":float(arm["base"].mean()),"gains":gain.tolist(),"score":score,"equal_area_score":float((area_weight@parent_g).mean()),"resolved_after":[float(arm["base"].mean()+v) for v in gain]})
    areas={}
    for area,ix in area_indices.items():
        avg=primary["G"][ix].mean(axis=0).mean(axis=1)
        top=sorted([i for i in eligible if primary["presence"][ix,i].any()],key=lambda i:(-avg[i],labels[i]["id"]))[:5]
        areas[area]={"parents":len(ix),"baseline":float(primary["base"][ix].mean()),"top":[{"id":labels[i]["id"],"name":labels[i]["name"],"score":float(avg[i])} for i in top]}
    with (OUT/"resource_priority.csv").open("w",newline="") as file:
        rows=[]
        for r in out:
            x={k:v for k,v in r.items() if k!="arms"};x["literal_names"]=" | ".join(x["literal_names"])
            for a in r["arms"]:
                key=f"a{a['a']}_k{a['k']}"
                x[key+"_score"]=a["score"];x[key+"_equal_area_score"]=a["equal_area_score"]
                x[key+"_conditional_touched_score"]=a["conditional_touched_score"]
                for i,v in enumerate(a["gains"]):x[key+"_gain"+str(i)]=v
            rows.append(x)
        w=csv.DictWriter(file,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    with (OUT/"portfolio.csv").open("w",newline="") as file:
        rows=[{**r,"plant_ids":" | ".join(r["plant_ids"]),"names":" | ".join(r["names"]),"gains":json.dumps(r["gains"]),"resolved_after":json.dumps(r["resolved_after"])} for r in portfolios]
        w=csv.DictWriter(file,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report={"protocol":"def1d18e8c0076a717ce75a250726d736e418e66","status":"MEASUREMENT_DESIGN_COMPLETE_NO_EMPIRICAL_HEIGHTS",
        "support":{"bats":len(diet),"parents":len(panel),"cells":sum(p["cells"] for p in panel),"pair_cells":sum(p["denom"] for p in panel),"areas":len(area_indices),"candidate_plants":len(eligible)},
        "source_names":{"ledger_fields":ledger_fields,"accepted_fields":accepted_fields},"audit":AUD,
        "baselines":[{"a":a["a"],"k":a["k"],"robust":float(a["base"].mean()),"raw_robust":a["base_counts"]} for a in arms],
        "top":out[:15],"frequency_top":[plant_record(i) for i in frequency[:10]],"portfolios":portfolios,"areas":areas,
        "scope":"Hypothetical exact measurements at every relevant parent, equal label weights, all known labels at a/.5/1-a. Design score not expectation, no actual heights or resource quantity. No refit."}
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("IPS10_REPORT="+json.dumps(report,separators=(",",":"),allow_nan=False),flush=True)
if __name__=="__main__":main()
