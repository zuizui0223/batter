"""V57: optimistic all-species support ceiling; no habitat rasters or ecological outcomes."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v54a_global_occurrence_support as v54

OUT=Path("macro_fd_v57_result.json")
CONTRACT="4dd21ca037b7bce55332719db090e9fbd3b5d9bf"
PRIOR_SHA="81bcd5df6c4a6e1196a82232cd9d550f9d7919fb83267b1071528481f3ec523d"
PRIOR_ZIP="99dac92d294802ad6c708e38494c92e958ab6de5c520e404cc3b3f87c14f0003"
METHODS=list(v54.METHODS)
v54.OUT=OUT

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V57_STAGE",o["status"],flush=True)

def stats(rows):
    names={s for r,s in rows}
    return {"species":len(names),"genera":len({s.split("_")[0] for s in names}),"species_region_rows":len(rows)}

def ceiling(rows,roster):
    rows=set(rows)
    rr={}
    for region in [*v54.REG,"other"]:
        a={(r,s) for r,s in rows if r==region}
        old={(r,s) for r,s in a if s in roster}
        t=stats(a)
        rr[region]={"all":t,"V34":stats(old),"additional_species":len(a)-len(old),
                    "eligible_names":sorted(s for r,s in a),"missing_V34_names":sorted(s for r,s in a if s not in roster),
                    "necessary_region_pass":t["species"]>=10 and t["genera"]>=5}
    q=[r for r in v54.REG if rr[r]["necessary_region_pass"]]
    a=stats({(r,s) for r,s in rows if r in q})
    return {"regions":rr,"global_all":stats(rows),"global_V34":stats({(r,s) for r,s in rows if s in roster}),
            "qualifying_regions":q,"qualified_region_union":a,
            "necessary_gate_pass":len(q)>=4 and a["species"]>=40 and a["genera"]>=20,
            "limits":"Optimistic ceiling: all taxa granted complete traits, no family or focal-exclusion constraint, no environmental validity screen."}

def primary_census(d,roster,prior):
    observed=set(d.label)
    assert len(observed)==618
    u,f,v,groups=v54.matched_rows(d,observed)
    results={};gsets={};msets={}
    replay_count=0
    for tag in METHODS:
        m=v54.METHODS[tag]
        sel=lambda a:a if m is None else a[a.method.isin(m)]
        geo=v54.species_stats(sel(f));mat=v54.species_stats(sel(v),True)
        gp={k for k,x in geo.items() if x["pass"]};mp={k for k,x in mat.items() if x["pass"]}
        assert mp<=gp
        old=prior["methods"][tag]
        oldrows={(r["region"],r["species"]):r for r in old["species_support"]}
        assert set(oldrows)=={k for k in geo if k[1] in roster}
        for k,x in oldrows.items():
            assert x["geographic"]==geo[k],("geographic replay",tag)
            assert x["matched"]==mat.get(k,{"cells":0,"blocks_ge5":0,"providers":0,"pass":False}),("matched replay",tag)
            replay_count+=1
        assert stats({k for k in gp if k[1] in roster})=={k:old["geographic_upper_bound"]["global_full"][k] for k in ("species","genera","species_region_rows")}
        assert stats({k for k in mp if k[1] in roster})=={k:old["target_group_support"]["global_full"][k] for k in ("species","genera","species_region_rows")}
        assert len(sel(u))==old["label_rows"]
        assert len(sel(v)[sel(v).label.isin(roster)])==old["matched_focal_rows"]
        g=sel(groups)
        assert len(g[g.label.isin(roster)])==old["qualified_focal_strata"]
        gsets[tag]=gp;msets[tag]=mp
        results[tag]={"geographic_ceiling":ceiling(gp,roster),"matched_ceiling":ceiling(mp,roster),
                      "deduplicated_rows":len(sel(u)),"matched_focal_rows":len(sel(v)),
                      "qualified_focal_strata":len(g)}
    gm=gsets["acoustic"]&gsets["capture_specimen"];mm=msets["acoustic"]&msets["capture_specimen"]
    old=prior["method_common_support"]["global_full"]
    assert stats({k for k in mm if k[1] in roster})=={k:old[k] for k in ("species","genera","species_region_rows")}
    results["method_intersection"]={"geographic_ceiling":ceiling(gm,roster),"matched_ceiling":ceiling(mm,roster)}
    return results,replay_count

def main():
    o={"status":"START","contract":CONTRACT,"scope":"Trait-independent necessary support ceiling, no ecological model."}
    save(o)
    try:
        v54.selftest()
        prior=v54.pinned_json(15438379324,PRIOR_ZIP,"macro_fd_v54a_result.json",PRIOR_SHA)
        assert prior["status"]=="PRE_ENVIRONMENT_SUPPORT_STOP" and not prior["primary_support_pass"]
        names,excluded,fam=v54.roster(o)
        o["status"]="EXACT_V54_SOURCE_REPLAY";save(o)
        d=v54.prepare(v54.extract(o),o)
        for key in ("raw_extraction","screen_attrition","replay","raw_flags","screened_world","partitions"):
            assert o[key]==prior[key],("V54 extraction replay mismatch",key)
        d=d[d.period.eq("primary")].copy()
        p=prior["scenarios"]["primary_1000m"]
        assert len(d)==p["records"]==295636
        assert d.label.nunique()==p["species_all_bats"]==618
        assert len(d[v54.CELL].drop_duplicates())==p["cells"]==20918
        assert d.provider.nunique()==p["providers"]==296
        assert d.method.value_counts().to_dict()==p["record_methods"]
        o["primary_replay"]={"records":len(d),"species":int(d.label.nunique()),"cells":20918,"providers":296,"methods":p["record_methods"]}
        o["status"]="ALL_SPECIES_CENSUS";save(o)
        o["methods"],n=primary_census(d,names,p)
        o["replayed_V34_species_method_rows"]=n
        o["necessary_all_method_gate"]=o["methods"]["all"]["matched_ceiling"]["necessary_gate_pass"]
        o["necessary_cross_method_gate"]=o["methods"]["method_intersection"]["matched_ceiling"]["necessary_gate_pass"]
        o["status"]="CEILING_COMPLETE"
        save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="REPLAY_OR_CENSUS_STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:250]
        save(o);raise
if __name__=="__main__":main()
