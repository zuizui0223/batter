"""V39: observed capture study trait admission gaps and overlap. Aggregate only."""
from collections import Counter,defaultdict
from pathlib import Path
import hashlib,io,json,os,subprocess,zipfile
import numpy as np,pandas as pd
import macro_fd_v38_biotime_admission as b
import macro_fd_v34_global_sensory_geography as q
import macro_fd_v32_regional_pool_transfer as v
OUT=Path("macro_fd_v39_result.json")
ROOT=Path(__file__).resolve().parent
IDS=["348","515","516","675","834"]
def save(o):OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=q.numpy_scalar)+"\n");print("V39_STAGE",o["status"],flush=True)
def prior(o):
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15312829543/zip"
    z=b.TMP/"v38.zip";r={}
    b.public_get(url,z,2*1024**2,r,5160,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
    assert r["sha256"]=="89484c2c1b5919b6e04aa1d85802776b0dabcc8a841f00089cd87b052829802d"
    with zipfile.ZipFile(z) as f:
        assert f.testzip() is None;raw=f.read("macro_fd_v38_result.json")
    assert b.digest(raw)=="a4957e5347fbe187393cb2b790c8ac7e52bf59fe20fcc04c1f2029a9694e3342"
    p=json.loads(raw);assert p["status"]=="COMPLETE_SUPPORT_AUDIT"
    o["prior_receipt"]=r
    return p
def exact(d):
    n=d.valid_name.map(b.norm)
    return d.resolution.str.strip().str.casefold().eq("species")&n.str.fullmatch(r"[a-z][a-z-]+_[a-z][a-z-]+")&~n.str.split("_").str[-1].isin(["sp","spp","cf","aff","unknown","indet"])
def support_small(d,exact,mask):
    r=b.support(d,mask,exact)
    fields=["positive_joint_species","coverage_exact_labels","eligible_events","eligible_coordinate_years","coordinates_two_eligible_years","consecutive_year_pairs_equal_month_coverage","consecutive_year_pairs_two_changed_each_side"]
    return {k:r[k] for k in fields}
def overlap(a,c):
    # A date-coordinate-species key is coarser than the published event descriptor.
    # A shared key or equal count is not proven identical capture history.
    keys=["LATITUDE","LONGITUDE","YEAR","MONTH","DAY","label"]
    def group(d):
        t=d.copy()
        t["label"]=t.valid_name.map(b.norm);t["count"]=pd.to_numeric(t.ABUNDANCE,errors="coerce")
        t=t.loc[exact(t)&t["count"].gt(0)].copy()
        for k in keys[:-1]:t[k]=pd.to_numeric(t[k],errors="coerce")
        t=t.dropna(subset=keys)
        return t.groupby(keys,sort=False).agg(abundance=("count","sum"),rows=("count","size"))
    x,y=group(a),group(c);z=x.join(y,lsuffix="_675",rsuffix="_834",how="inner")
    return {"coarse_key_definition":"exact coordinates + calendar date + exact species; ignores sample/plot label",
            "keys_675":len(x),"keys_834":len(y),"common_keys":len(z),"coverage_675":len(z)/len(x),"coverage_834":len(z)/len(y),
            "equal_aggregate_count_keys":int(np.isclose(z.abundance_675,z.abundance_834,rtol=0,atol=1e-12).sum()),
            "keys_with_multiple_rows_675":int((x.rows>1).sum()),"keys_with_multiple_rows_834":int((y.rows>1).sum()),
            "common_keys_multiple_rows":int(((z.rows_675>1)|(z.rows_834>1)).sum()),
            "shared_coarse_key_jaccard":len(z)/(len(x)+len(y)-len(z)),
            "no_deduplication_performed":True}
def main():
    o={"status":"START","stage":"V39 capture trait gap audit","studies":{}}
    b.TMP.mkdir(exist_ok=True);b.OUT=OUT
    try:
        old=prior(o);joint,ranges=b.roster(o)
        a=q.source(o);w=q.wing(o)
        aa,bb,_=v.acquire(o);tab=v.mapping(aa,bb,sorted(ranges),w,o)
        ref=json.loads((ROOT/"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json").read_text())
        assert o["sources"]==ref["sources"] and o["trait_mapping"]==ref["trait_mapping"]
        W=set(w.index);A=set(a.index);D=set(tab.index);R=set(ranges)
        assert joint==W&A&D&R
        o["domain_counts"]={"physical":len(W),"acoustic":len(A),"strategy":len(D),"range":len(R),"intersection":len(joint)}
        o["status"]="TRAITS_VERIFIED";save(o)
        b.get_sources(o)
        assert o["zenodo"]["files"]==old["zenodo"]["files"],"source mismatch"
        subprocess.run(["Rscript",str(ROOT/"macro_fd_v38_biotime_extract.R"),str(b.TMP)],check=True,timeout=480)
        d=pd.read_csv(b.TMP/"candidate_rows.csv",dtype=str,keep_default_na=False)
        meta=pd.read_csv(b.TMP/"biotime_v2_metadata_15April25.csv",dtype=str,keep_default_na=False,encoding="utf-8-sig")
        assert len(d)==40263 and "PERMISSIONS" in meta
        o["status"]="CANDIDATES_EXTRACTED";save(o)
        p={r["id"]:r for r in old["candidate_studies"]}
        byname=defaultdict(dict)
        for i in IDS:
            t=d.loc[d.STUDY_ID==i].copy();n=t.valid_name.map(b.norm);ex=exact(t)
            positive=pd.to_numeric(t.ABUNDANCE,errors="coerce").gt(0)
            counts=n[ex&positive].value_counts();nm=set(counts.index)
            assert len(nm)==p[i]["support"]["positive_exact_species"]
            assert len(nm&joint)==p[i]["support"]["positive_joint_species"]
            fields={"physical":W,"acoustic":A,"strategy":D,"range":R}
            r={"exact_positive_species":len(nm),"joint_species":len(nm&joint),"source_presence":{k:len(nm&s) for k,s in fields.items()},
               "missing_pattern_counts":dict(Counter("+".join(k for k,s in fields.items() if sp not in s) or "complete" for sp in nm)),
               "positive_exact_rows":int((ex&positive).sum()),"matched_rows":int((ex&positive&n.isin(joint)).sum()),
               "permissions_field_nonempty":bool(meta.loc[meta.STUDY_ID==i,"PERMISSIONS"].str.strip().ne("").all())}
            combos={"original":joint,"fill_physical_only":A&D&R,"fill_acoustic_only":W&D&R,
                    "fill_strategy_only":W&A&R,"fill_range_only":W&A&D,
                    "fill_physical_and_acoustic":D&R,"all_exact_labels":nm}
            r["counterfactual_support"]={k:support_small(t,ex,ex&n.isin(s)) for k,s in combos.items()}
            orig=r["counterfactual_support"]["original"];assert orig["eligible_coordinate_years"]==p[i]["support"]["eligible_coordinate_years"]
            for sp,k in counts.items():byname[sp][i]=int(k)
            o["studies"][i]=r
            print("V39_STUDY",i,json.dumps(r,default=q.numpy_scalar),flush=True)
            save(o)
        rows=[]
        for n,counts in sorted(byname.items()):
            missing=[k for k,s in [("physical",W),("acoustic",A),("strategy",D),("range",R)] if n not in s]
            independent=set(counts);independent.discard("834")
            if "834" in counts:independent.add("675")
            rows.append({"species":n,"missing":missing,"positive_rows_by_study":counts,"distinct_projects":len(independent)})
        o["species_gap"] = sorted(rows,key=lambda r:(-r["distinct_projects"],len(r["missing"]),r["species"]))
        o["honduras_overlap"]=overlap(d.loc[d.STUDY_ID=="675"],d.loc[d.STUDY_ID=="834"])
        print("V39_OVERLAP",json.dumps(o["honduras_overlap"]),flush=True)
        o["status"]="COMPLETE_GAP_AUDIT";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:180]
        save(o);raise
if __name__=="__main__":main()
