"""MR5: held-source interaction overlap vs fixed external lists; no previous fit."""
import hashlib,io,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
# Reuse pinned MR2 source loader and replay, not scoring or permutations.
p=Path(__file__).with_name("mr2_resource_assemblage.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="c8affea1c0c21135423e8fa0aa118263bded1ff3","MR2 loader")
prefix,sep,_=raw.decode().partition("\ndef jac(");req(bool(sep),"loader boundary")
ns={"__name__":"mr5_source","__file__":str(p)}
exec(compile(prefix,str(p),"exec"),ns)
def jac(a,b):return len(a&b)/len(a|b) if a|b else None
def close(x,y,m):req(abs(x-y)<1e-10,m)
def prepare(tag):
    if tag=="new_world":
        q=ns["nwL"].copy();ref="RefCode";match="status";plant=ns["nwplant"];rg=ns["nwrg"];l2={str(k):str(v) for k,v in ns["ns"]["l2"].items()}
        q["group"]=q.area.map(l2);q["area_exact"]=q.area;q["unit_site"]=q.SiteCode
        q=q[q.area_status.eq("UNIQUE")&q.group.notna()].copy()
    else:
        q=ns["L"].copy();ref="ref_id";match="name_status";plant=ns["plant"];rg=ns["rg"];l2=ns["level"]
        cw=json.loads(Path(__file__).with_name("b59c_region_crosswalk.json").read_text())
        # The original record-specific region is retained, not inferred from all regions of a reference.
        q["group"]=q.country_region.map(lambda s:str(cw[s][0]) if len(cw[s])==1 else None)
        q["area_exact"]="";q["unit_site"]=""
        q=q[q.group.notna()].copy()
    q["ref"]=q[ref];q["good"]=q[match].eq("matched")&q.accepted_id.isin(plant)
    req(q.ref.isin(rg).all() and all(g in rg[r] for r,g in zip(q.ref,q.group)),"target reference geography")
    pg={s:{str(l2[a]) for a in areas if a in l2} for s,areas in plant.items()}
    unknown=sorted({a for areas in plant.values() for a in areas if a not in l2})
    req(not unknown,"native checklist groups missing: "+str(unknown[:10]))
    # Full source for external lists retains all eligible literal region records.
    src=ns["nwL"] if tag=="new_world" else ns["L"]
    cache={}
    def ext(groups):
        key=tuple(sorted(set(groups)))
        if key in cache:return cache[key]
        qq=src[~src[ref].map(lambda r:bool(set(key)&rg[r]))].copy()
        req(not any(set(key)&rg[r] for r in qq[ref]),"held entire source exclusion")
        out={}
        for s,z in qq.groupby("bat"):
            a=z[z[match].eq("matched")&z.accepted_id.isin(plant)]
            ids=set(a.accepted_id);refs=set(a[ref]);cov=a.plant.nunique()/z.plant.nunique()
            if len(ids)>=3 and cov>=.8 and len(refs)>=2:out[s]=(ids,refs)
        cache[key]=out
        return out
    return q,plant,pg,ext
def counts(d):
    if not len(d):return dict(rows=0,pairs=0,bats=0,refs=0,groups=0,group_pairs=0,unit_pairs=0)
    return dict(rows=len(d),pairs=d[["a","b"]].drop_duplicates().shape[0],bats=len(set(d.a)|set(d.b)),refs=len(set(d.ref1)|set(d.ref2)),groups=len(set(d.group1)|set(d.group2)),group_pairs=d.gpair.nunique(),unit_pairs=d.upair.nunique())
def wpair(d):
    w=1/d.groupby(["a","b"]).a.transform("size")/d[["a","b"]].drop_duplicates().shape[0]
    close(float(w.sum()),1,"pair weight");return w.to_numpy(float)
def wgeo(d):
    w=1/d.groupby(["gpair","upair"]).a.transform("size")/d.groupby("gpair").upair.transform("nunique")/d.gpair.nunique()
    close(float(w.sum()),1,"geo weight");return w.to_numpy(float)
def metrics(d,w):
    y=d.observed_delta.to_numpy(float);x=d.predicted_delta.to_numpy(float)
    l0=float(w@(y*y));l1=float(w@((y-x)**2))
    a=x-w@x;b=y-w@y;cv=float(w@(a*b));den=np.sqrt((w@(a*a))*(w@(b*b)))
    both=(abs(x)>1e-12)&(abs(y)>1e-12)
    return dict(MSE_zero=l0,MSE_geography=l1,gain=l0-l1,relative_gain=(l0-l1)/l0 if l0>0 else None,
        covariance=cv,r=cv/den if den>1e-12 else None,through_origin_slope=float(w@(x*y)/(w@(x*x))) if w@(x*x)>1e-12 else None,
        observed_abs_change=float(w@abs(y)),predicted_abs_change=float(w@abs(x)),same_direction=float(w@(np.sign(x)==np.sign(y))),
        nonzero_sign_agreement=float(w[both]@(np.sign(x[both])==np.sign(y[both]))/w[both].sum()) if both.any() else None,
        observed_zero_switch=float(w@((d.obs1==0)^(d.obs2==0))),predicted_zero_switch=float(w@((d.pred1==0)^(d.pred2==0))),
        target_recovery=float(w@d.target_recovery),target_native_agreement=float(w@d.target_native_agreement),
        mean_target_list_size=float(w@d.mean_target_list_size))
def run(tag,grain,minimum):
    q,plant,pg,external=prepare(tag)
    q=q.copy()
    q["loc"]=q.group if grain=="broad" else q.area_exact
    q["unit"]=q.ref+"::"+q.group+("::"+q.unit_site if grain=="site" else "")
    present=lambda s,loc: loc in (pg[s] if grain=="broad" else plant[s])
    def avail(a,loc):return {s for s in a if present(s,loc)}
    unit=[];elig=[]
    for u,v in q.groupby("unit",sort=True):
        req(v.ref.nunique()==v.group.nunique()==v["loc"].nunique()==1,"unit geography")
        lists={}
        for s,z in v.groupby("bat"):
            a=z[z.good];ids=set(a.accepted_id);cov=a.plant.nunique()/z.plant.nunique();ok=len(ids)>=minimum and cov>=.8
            elig.append(dict(unit=u,bat=s,ref=v.ref.iloc[0],group=v.group.iloc[0],loc=v["loc"].iloc[0],known_ids=len(ids),coverage=cov,eligible=ok))
            if ok:lists[s]=ids
        if len(lists)>=2:unit.append(dict(unit=u,ref=v.ref.iloc[0],group=v.group.iloc[0],loc=v["loc"].iloc[0],lists=lists))
    stem=f"{tag}_{grain}_min{minimum}"
    pd.DataFrame(elig).to_csv(OUT/(stem+"_target_support.csv"),index=False)
    net=[]
    for v in unit:
        for a,b in itertools.combinations(sorted(v["lists"]),2):
            net.append(dict(unit=v["unit"],ref=v["ref"],group=v["group"],loc=v["loc"],a=a,b=b,A=v["lists"][a],B=v["lists"][b]))
    # Independent target documents; no local source used in external lists.
    pairs={}
    for r in net:pairs.setdefault((r["a"],r["b"]),[]).append(r)
    rows=[]
    for (a,b),rr in sorted(pairs.items()):
        rr=sorted(rr,key=lambda v:(v["group"],v["unit"]))
        for u,v in itertools.combinations(rr,2):
            if u["group"]==v["group"] or u["ref"]==v["ref"]:continue
            g,h=u["group"],v["group"]
            z=dict(a=a,b=b,ref1=u["ref"],ref2=v["ref"],group1=g,group2=h,unit1=u["unit"],unit2=v["unit"],loc1=u["loc"],loc2=v["loc"],gpair=g+"|"+h,upair=u["unit"]+"|"+v["unit"],eligible=False,defined=False,obs1=jac(u["A"],u["B"]),obs2=jac(v["A"],v["B"]))
            z["observed_delta"]=z["obs2"]-z["obs1"]
            ext=external([g,h])
            if a in ext and b in ext:
                A,ra=ext[a];B,rb=ext[b]
                req(not ({u["ref"],v["ref"]}&(ra|rb)),"target ref leakage")
                a1,b1=avail(A,u["loc"]),avail(B,u["loc"]);a2,b2=avail(A,v["loc"]),avail(B,v["loc"])
                actual=[u["A"],u["B"],v["A"],v["B"]];pred=[A,B,A,B];lo=[u["loc"],u["loc"],v["loc"],v["loc"]]
                rec=[len(x&y)/len(x) for x,y in zip(actual,pred)];nat=[len(avail(x,l))/len(x) for x,l in zip(actual,lo)]
                z.update(eligible=True,defined=all(bool(x) for x in [a1,b1,a2,b2]),full_J=jac(A,B),pred1=jac(a1,b1),pred2=jac(a2,b2),target_recovery=float(np.mean(rec)),target_native_agreement=float(np.mean(nat)),mean_target_list_size=float(np.mean([len(x) for x in actual])),external_a_ids="|".join(sorted(A)),external_b_ids="|".join(sorted(B)),external_a_refs="|".join(sorted(ra)),external_b_refs="|".join(sorted(rb)),target_a1_ids="|".join(sorted(u["A"])),target_b1_ids="|".join(sorted(u["B"])),target_a2_ids="|".join(sorted(v["A"])),target_b2_ids="|".join(sorted(v["B"])))
                if z["defined"]:z["predicted_delta"]=z["pred2"]-z["pred1"]
            rows.append(z)
    cols=["a","b","ref1","ref2","group1","group2","gpair","upair","eligible","defined"]
    d=pd.DataFrame(rows) if rows else pd.DataFrame(columns=cols)
    d.to_csv(OUT/(stem+"_contrasts.csv"),index=False)
    e=d[d.eligible.astype(bool)].copy();z=d[d.defined.astype(bool)].copy()
    out=dict(target_rows=len(q),target_units=len(unit),target_refs=len({v["ref"] for v in unit}),target_bats=len({s for v in unit for s in v["lists"]}),target_pairs=len(pairs),target_pair_unit_rows=len(net),candidate=counts(d),eligible=counts(e),defined=counts(z),status="SUPPORT_STOP")
    if len(d):
        w=wpair(d);out["eligible_weight"]=float(w@d.eligible.astype(bool));out["defined_weight"]=float(w@d.defined.astype(bool))
    if len(z):
        w=wpair(z);out["pair_equal"]=metrics(z,w);out["geography_equal"]=metrics(z,wgeo(z))
        gp={g:metrics(v,wpair(v))["gain"] for g,v in z.groupby("gpair")}
        loo={g:metrics(v,wpair(v))["gain"] if len(v) else None for g in sorted(set(z.group1)|set(z.group2)) for v in [z[(z.group1!=g)&(z.group2!=g)]]}
        # Leave one species pair out, using remaining equal-pair weights.
        pairloo=[]
        for (a,b),v in z.groupby(["a","b"]):
            vv=z[~((z.a==a)&(z.b==b))]
            if len(vv):pairloo.append(metrics(vv,wpair(vv))["gain"])
        co=out["defined"]
        gate=co["pairs"]>=10 and co["bats"]>=10 and co["refs"]>=5 and co["groups"]>=4 and co["group_pairs"]>=6 and co["rows"]>=20 and out["defined_weight"]>=.6
        m=out["pair_equal"];agree=sum(v>0 for v in gp.values())
        out.update(status="SUPPORT_PASS" if gate else "SUPPORT_STOP",group_pair_gain=gp,positive_group_pairs=agree,leave_group_gain=loo,leave_pair_gain_range=[min(pairloo),max(pairloo)] if pairloo else None,screen=bool(gate and m["gain"]>0 and m["covariance"]>0 and agree*3>=2*len(gp) and loo and all(v is not None and v>0 for v in loo.values())))
    # Single-target recovery is an observed-link diagnostic, with candidate nonrecords not labelled absences.
    lr=[]
    for v in unit:
        ext=external([v["group"]])
        for s,a in v["lists"].items():
            if s not in ext:continue
            A,refs=ext[s];req(v["ref"] not in refs,"single source exclusion")
            Ap=avail(A,v["loc"]);An=A-Ap
            lr.append(dict(unit=v["unit"],ref=v["ref"],group=v["group"],loc=v["loc"],bat=s,target_n=len(a),external_n=len(A),available_n=len(Ap),unavailable_n=len(An),target_native_n=len(avail(a,v["loc"])),recorded_external=len(a&A),recorded_available=len(a&Ap),recorded_unavailable=len(a&An),target_ids="|".join(sorted(a)),external_ids="|".join(sorted(A)),external_refs="|".join(sorted(refs))))
    l=pd.DataFrame(lr);l.to_csv(OUT/(stem+"_link_recovery.csv"),index=False)
    if len(l):
        l["full_recovery"]=l.recorded_external/l.target_n;l["filtered_recovery"]=l.recorded_available/l.target_n
        # Equal bat-unit weight. Same unit subset with available and unavailable candidates for rate contrast.
        m=l[(l.available_n>0)&(l.unavailable_n>0)].copy()
        out["link_recovery"]=dict(bat_units=len(l),bats=l.bat.nunique(),refs=l.ref.nunique(),groups=l.group.nunique(),full_recovery=float(l.full_recovery.mean()),filtered_recovery=float(l.filtered_recovery.mean()),native_agreement=float((l.target_native_n/l.target_n).mean()),matched_both_candidate_classes=len(m),recorded_fraction_available=float((m.recorded_available/m.available_n).mean()) if len(m) else None,recorded_fraction_unavailable=float((m.recorded_unavailable/m.unavailable_n).mean()) if len(m) else None)
    return out
nw=run("new_world","broad",3);ow=run("old_world","broad",3)
out=dict(stage="MR5",status="COMPUTED",new_world=nw,old_world=ow,sensitivity={"nw_min2":run("new_world","broad",2),"ow_min2":run("old_world","broad",2),"nw_site_min3":run("new_world","site",3)},primary_recurrence=bool(nw.get("screen",False) and ow.get("screen",False)),limits="Held published qualitative interactions, not new field campaigns or standardized consumption. OW reference-region pools not local assemblages. Fixed dual-group external list prediction; unrecorded links not absence, no p values or causal effects.")
(OUT/"result.json").write_text(dump(out));print("MR5_RESULT",dump(out),flush=True)
