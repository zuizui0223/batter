"""Reopen exact archived forest counts and replay the potential-capacity bridge."""
from pathlib import Path
from collections import Counter
import hashlib,io,json,math
import numpy as np,pandas as pd
from partial_id_vertical_fd import artifact,pinned
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import wing,blob
from joint_vertical_capacity import domains,solve
from joint_trait_pairing_null import support
OUT=Path("observed_vertical_capacity.json")
R=4999
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("OBSERVED_CAPACITY_STAGE",o["status"],flush=True)
def score(X,q):
    q=np.asarray(q,float);p=q.mean(axis=-1);z=q@X/len(X);n=np.sum(z*z,axis=-1);den=p*(1-p)
    return np.divide(n,den,out=np.zeros_like(n),where=den>1e-14)
def cap(X):
    n=len(X);best=0.
    assert 2<=n<=20
    for i in range(1,2**n-1,32768):
        B=((np.arange(i,min(2**n-1,i+32768),dtype=np.int64)[:,None]>>np.arange(n))&1).astype(float)
        best=max(best,float(np.max(score(X,B))))
    a,b,_=solve(X);assert a-1e-9<=best<=b+1e-9
    return best
def null_result(J,Q,y):
    s=score(J,Q)
    return {"mean":float(s.mean()),"gain":float(y-s.mean()),"upper_tail_rank":float((1+np.sum(s>=y-1e-12))/(1+len(s)))}
def calc(d,traits,fam,e,key):
    X=traits.loc[d.species].to_numpy(float)
    dw=domains(X)
    if dw is None:return {"status":"DEGENERATE_DOMAIN"}
    A,W=dw;J=np.c_[A,W]/np.sqrt(2)
    N=d.low.to_numpy(np.int64)+d.high.to_numpy(np.int64)
    H=d.high.to_numpy(np.int64);L=d.low.to_numpy(np.int64)
    q=H/(H+e*L)
    caps=[cap(U) for U in [A,W,J]]
    v=[float(score(U,q)) for U in [A,W,J]]
    assert v[2]<=caps[2]+1e-10 and abs(v[2]-(v[0]+v[1])/2)<1e-10
    assert (caps[0]+caps[1])/2>=caps[2]-1e-10
    seed=int.from_bytes(hashlib.sha256(("20261204:"+":".join(key)).encode()).digest()[:8],"little")
    rng=np.random.default_rng(seed)
    sh=np.array([rng.permutation(q) for _ in range(R)])
    hp=rng.multivariate_hypergeometric(N,int(H.sum()),size=R)
    qp=hp/(hp+e*(N-hp))
    ns={"allocation":null_result(J,sh,v[2]),"counts":null_result(J,qp,v[2])}
    ff=fam.loc[d.species].to_numpy();groups=[np.flatnonzero(ff==k) for k in sorted(set(ff))]
    ways,mobile=support(q,groups)
    a={"attainable_assignments":str(ways),"movable_fraction":mobile}
    if ways>=20 and mobile>=.2:
        draws=[];seen=set()
        for i in range(R):
            p=q.copy()
            for g in groups:p[g]=rng.permutation(q[g])
            seen.add(p.tobytes());draws.append(p)
        a["distinct_sampled"]=len(seen)
        if len(seen)>=20:a.update(status="SCORED",**null_result(J,np.array(draws),v[2]))
        else:a["status"]="SAMPLED_SUPPORT_STOP"
    else:a["status"]="SUPPORT_STOP"
    ns["family_allocation"]=a
    return {"status":"SCORED","species":len(d),"lower":int(L.sum()),"upper":int(H.sum()),"effort_ratio":e,
            "acoustic_cap":caps[0],"wing_cap":caps[1],"capacity":caps[2],
            "coordination_cost":max(0.,(caps[0]+caps[1])/2-caps[2]),
            "recorded_acoustic":v[0],"recorded_wing":v[1],"recorded_joint":v[2],
            "fraction_capacity":v[2]/caps[2] if caps[2]>1e-15 else None,"nulls":ns}
def summary(rows):
    out={}
    for m in ("acoustic","capture"):
        rr=[r for r in rows if r["method"]==m and r["status"]=="SCORED"]
        fs=sorted({r["forest"] for r in rr})
        def forest_values(sub,fn):
            return [float(np.mean([fn(r) for r in sub if r["forest"]==f])) for f in sorted({r["forest"] for r in sub})]
        def avg(fn):
            x=forest_values(rr,fn);return float(np.mean(x)) if x else None
        d={"forests":len(fs),"panels":len(rr),"mean_recorded_joint":avg(lambda r:r["recorded_joint"]),
           "mean_fraction_capacity":avg(lambda r:r["fraction_capacity"]),"nulls":{}}
        for k in ["allocation","counts","family_allocation"]:
            ss=[r for r in rr if r["nulls"][k].get("status","SCORED")=="SCORED"]
            x=forest_values(ss,lambda r:r["nulls"][k]["gain"])
            d["nulls"][k]={"forests":len(x),"panels":len(ss),"mean_gain":float(np.mean(x)) if x else None,
                           "positive_forests":int(np.sum(np.asarray(x)>0)),
                           "leave_one_forest_mean_range":[float(min((sum(x)-v)/(len(x)-1) for v in x)),float(max((sum(x)-v)/(len(x)-1) for v in x))] if len(x)>1 else None}
        out[m]=d
    return out
def main():
    o={"status":"START","limits":["archived two-stratum recorded shares, not true flight-height distribution","capture and acoustic modalities separate","nominal effort only","equal species weights not abundance","conditional descriptive reference ranks; not independent sampling p-values","not external validation"]}
    try:
        m0=artifact(15798770033,"9fc20d7c657f0706c12090f0862531a34d8e3b4341fa6921a3e6e8dedb69fefe")
        assert json.loads(m0.read("mass_conditioned_pairing_null.json"))["status"]=="COMPLETE_MASS_REFERENCE"
        at=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
        atm=json.loads(at.read("acoustic_atmosphere_atlas.json"));assert len(atm["species"])==262
        a=source(o);w=wing(o)
        joint=sorted(set(atm["species"])&set(w.index));assert len(joint)==147
        pf=a.loc[joint,"PF"].to_numpy(float);assert np.array_equal(pf,np.array([atm["species"][n]["PF_kHz"] for n in joint]))
        t=np.c_[np.log(pf),w.loc[joint,"AR"].to_numpy(float),np.log(w.loc[joint,"WL_N_m2"].to_numpy(float))]
        sd=t.std(0);traits=pd.DataFrame(t/sd,index=joint,columns=["logPF","AR","logWL"])
        mb=Path("phylacine/Data/Ranges/Spatial_metadata.csv").read_bytes();assert blob(mb)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(io.BytesIO(mb));meta["name"]=meta["Binomial.1.2"].str.strip().str.casefold()
        fam=meta.set_index("name")["Family.1.2"];assert fam.index.is_unique and fam.loc[joint].notna().all()
        f=pinned("33d12d9e6f2ca8b5082a66dbca14a04d84a336f9","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d")
        d=pd.read_csv(io.BytesIO(f),dtype=str,keep_default_na=False)
        assert len(d)==594 and list(d.columns)==["forest","method","condition","species","low","high","effort_ratio","source","source_species","records","tree_match"]
        assert set(d.method)=={"acoustic","capture"}
        for k in ("low","high","effort_ratio"):d[k]=pd.to_numeric(d[k],errors="coerce")
        valid=np.isfinite(d[["low","high","effort_ratio"]]).all(1)&(d.low>=0)&(d.high>=0)&(d.low==np.floor(d.low))&(d.high==np.floor(d.high))&(d.effort_ratio>0)
        d["valid"]=valid;d["n"]=d.low+d.high
        d["matched"]=d.species.isin(joint);d["historical"]=d.species!=d.source_species
        o["support"]={"archive_rows":len(d),"forests":int(d.forest.nunique()),"panel_groups":int(d.groupby(["forest","method","condition"]).ngroups),"matched_rows":int(d.matched.sum()),"invalid_rows":int((~valid).sum()),"joint_trait_species":len(joint)}
        assert o["support"]["matched_rows"]==186
        o["cohorts"]={}
        for label,minsp,mincount,excl,conservative,raw in [
            ("primary",5,5,False,False,False),("small_roster",3,5,False,False,False),
            ("count10",5,10,False,False,False),("count10_conservative_coverage",5,10,False,True,False),
            ("historical_excluded",5,5,True,False,False),("raw_no_effort_adjustment",5,5,False,False,True)]:
            rows=[]
            for key,g in d.groupby(["forest","method","condition"],sort=True):
                base=g[g.valid&(g.n>=mincount)]
                den=int((g.valid&(g.n>=(5 if conservative else mincount))).sum())
                q=base[base.matched].copy()
                if excl:q=q[~q.historical]
                r={"forest":key[0],"method":key[1],"condition":key[2],"eligible_all_taxa":len(base),"coverage_denominator":den,
                   "matched_taxa":len(q),"coverage":len(q)/den if den else 0.,"historical_matched":int(q.historical.sum())}
                if q.species.duplicated().any():r["status"]="DUPLICATE_STOP"
                elif len(q)<minsp or not den or len(q)/den<.2:r["status"]="SUPPORT_STOP"
                elif len(q)>20:r["status"]="EXACT_ENUMERATION_BUDGET_STOP"
                elif q.effort_ratio.nunique()!=1:r["status"]="VARIABLE_EFFORT_STOP"
                elif min(q.low.sum(),q.high.sum())==0:r["status"]="ONE_LAYER_STOP"
                else:r.update(calc(q,traits,fam,1. if raw else float(q.effort_ratio.iloc[0]),key))
                rows.append(r)
            sm=summary(rows);o["cohorts"][label]={"summary":sm,"rows":rows}
            if label=="primary":
                # Confirm the previous local extraction, not random score selection.
                for k,n,v,rat in [("acoustic",3,.09603075000626445,.17375799195490874),("capture",6,.10269741059929864,.17865447412556343)]:
                    r=sm[k];assert r["forests"]==n and r["panels"]==n
                    assert abs(r["mean_recorded_joint"]-v)<1e-10 and abs(r["mean_fraction_capacity"]-rat)<1e-10
                o["preliminary_replay"]="PASS"
            o["status"]="COHORT_"+label;save(o)
            print("OBSERVED_CAPACITY_COHORT",json.dumps({"cohort":label,"summary":sm,"scored":[r for r in rows if r["status"]=="SCORED"]},allow_nan=False),flush=True)
        o["status"]="COMPLETE_RECORDED_LAYER_DIAGNOSTIC";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:250];save(o);raise
if __name__=="__main__":main()
