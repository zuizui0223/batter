"""Independent B64A support audit; no biological effects or transfer scores.

Usage: python stage_b64a_support_audit.py INPUT_ARCHIVES OUTPUT

INPUT_ARCHIVES contains the six pinned ZIPs listed in PINS. The qualified-binomial
coverage convention is retained separately from the conservative all-raw-name
sensitivity. Values are compiled species traits, not site-season measurements.
This does not import or rerun the B64A trait-bridge implementation.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import io
import itertools
import json
from pathlib import Path
import re
import zipfile

import numpy as np
import pandas as pd

PINS = {
    "b63b_verified_remote.zip": "92ed76966a3f1253639a2f89620d77072e93dc4e98612bc2a72885cd617eb453",
    "b58p_expanded_support.zip": "36556223adb56c8d1ec31b9502014b25b77addcc8d389fe93260b9d29f45d6fb",
    "b58o_sources.zip": "b8f574471cbaad6b65ed59dc417ffa271315f589e5a04521036e647164beae72",
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "neobat.zip": "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
    "b59b.zip": "dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90",
}


def archive(root, name):
    raw=(root/name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==PINS[name], "archive SHA256: "+name
    z=zipfile.ZipFile(io.BytesIO(raw))
    assert z.testzip() is None, "archive CRC: "+name
    names=[Path(k).name for k in z.namelist() if not k.endswith("/")]
    assert len(names)==len(set(names)), "archive unique basenames: "+name
    return {Path(k).name:z.read(k) for k in z.namelist() if not k.endswith("/")}


def csv(raw, **kwargs):
    return pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False,**kwargs)


def norm(x): return " ".join(str(x).strip().casefold().replace("_"," ").split())
def binomial(x):
    return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",x)) and not x.endswith(
        (" sp"," spp"," cf"," aff"," indet"))
def bv(s):
    a=s.str.casefold();assert a.isin(["true","false"]).all();return a.eq("true")
def joined(s): return "|".join(sorted(set(map(str,s))))
def js(x):
    return json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False,
        default=lambda a:a.item() if isinstance(a,np.generic) else str(a))



def main(input_root, output):
    OUT=output
    OUT.mkdir(parents=True,exist_ok=True)
    archives={name:archive(input_root,name) for name in PINS}
    def tab(name): return csv(archives["b58p_expanded_support.zip"][name])
    def read(name): return csv(archives["b63b_verified_remote.zip"][name])
    traits=tab("plant_log_traits.csv")
    prov=tab("expanded_trait_provenance.csv")
    receipt=tab("fruit_aggregate_receipt.csv")
    fruitrows=tab("fruit_source_rows.csv")
    assert len(traits)==367 and traits.accepted_id.is_unique
    assert not prov.duplicated(["accepted_id","trait"]).any()
    for t in ["FRDIAM","FRLENG","SDIAM","SLENG","HEIGHT"]:
        v=pd.to_numeric(traits[t],errors="coerce")
        assert not ((traits[t]!="") & ~np.isfinite(v)).any()
        traits["has_"+t]=np.isfinite(v)
        if t!="HEIGHT":
            p=prov[prov.trait==t].set_index("accepted_id")
            finite=traits[traits["has_"+t]].set_index("accepted_id")
            assert set(p.index)==set(finite.index)
            assert np.allclose(pd.to_numeric(finite.loc[p.index,t]),pd.to_numeric(p.log_value),rtol=0,atol=1e-12)
            traits[t+"_source"]=traits.accepted_id.map(p.source).fillna("")
    names = csv(archives["b58f.zip"]["plant_name_resolution.csv"])
    sites = csv(archives["b58f.zip"]["site_botanical_area.csv"])
    allraw = csv(archives["neobat.zip"]["NeoBat_Interactions_Records.csv"], encoding="latin1")
    props = csv(archives["b59b.zip"]["botanical_area_properties.csv"])
    wb = archives["b58o_sources.zip"]["Guerra2025_DatasetS2.xlsx"]
    assert hashlib.sha256(wb).hexdigest()=="2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e"
    guerra=pd.read_excel(io.BytesIO(wb),sheet_name="Fruit_and_seed_traits").fillna("")
    lookup0=defaultdict(set)
    for r in names[names.status=="matched"].itertuples():
        lookup0[norm(r.input_plant)].add(r.accepted_id)
        lookup0[norm(r.accepted_name)].add(r.accepted_id)
    lookup={k:next(iter(v)) for k,v in lookup0.items() if len(v)==1}
    guerra["accepted_id"]=guerra.WCVP_plant_species_name.map(norm).map(lookup).fillna("")
    gm=guerra[guerra.accepted_id!=""].groupby("accepted_id").agg(
        source_quality=("Source_Quality",joined),based_on_genus_average=("Based_on_GenusAverage",joined),
        source_notes=("Notes",joined),source_continuous=("Source_Continuous",joined),
        source_url=("URL",joined)).reset_index()
    gprov=prov[prov.source=="Guerra"].merge(gm,on="accepted_id",validate="many_to_one")
    assert gprov.source_quality.notna().all()
    gprov.to_csv(OUT/"adopted_guerra_provenance.csv",index=False)
    photos={t:set(gprov.loc[(gprov.trait==t)&gprov.source_quality.eq("Photograph"),"accepted_id"])
            for t in ["FRDIAM","SDIAM"]}
    genus_seed={"2778713"}
    assert set(gprov.loc[gprov.based_on_genus_average.eq("Yes"),"accepted_id"])==genus_seed
    drymonia_notes=gprov.loc[gprov.accepted_id.eq("2778713"),"source_notes"]
    assert drymonia_notes.str.contains("seed trait values",regex=False).all()
    assert drymonia_notes.str.contains("other Drymonia species",regex=False).all()
    traits["has_SDIAM_nonimputed"]=traits.has_SDIAM & ~traits.accepted_id.isin(genus_seed)
    traits["has_SLENG_nonimputed"]=traits.has_SLENG & ~traits.accepted_id.isin(genus_seed)
    traits["has_FRDIAM_excluding_documented_photographs"]=traits.has_FRDIAM & ~traits.accepted_id.isin(photos["FRDIAM"])
    traits["has_SDIAM_nonimputed_excluding_documented_photographs"]=(traits.has_SDIAM_nonimputed
                                            & ~traits.accepted_id.isin(photos["SDIAM"]))
    for name,cols in {
        "fruit_seed":["has_FRDIAM","has_SDIAM"],
        "fruit_height":["has_FRDIAM","has_HEIGHT"],
        "seed_height":["has_SDIAM","has_HEIGHT"],
        "fruit_seed_height":["has_FRDIAM","has_SDIAM","has_HEIGHT"],
        "fruit_seed_nonimputed":["has_FRDIAM","has_SDIAM_nonimputed"],
        "fruit_seed_height_nonimputed":["has_FRDIAM","has_SDIAM_nonimputed","has_HEIGHT"],
    }.items(): traits["has_"+name]=traits[cols].all(axis=1)
    traits["actual_attached_fruit_height_status"]="UNKNOWN_IN_LINKED_SOURCES"
    traits["actual_bat_feeding_height_status"]="UNKNOWN_IN_LINKED_SOURCES"
    cols=[c for c in traits if c.startswith("has_")]
    traitids={c:set(traits.loc[traits[c],"accepted_id"]) for c in cols}
    links=read("observed_area_food_links.csv")
    evidence=read("accepted_food_evidence.csv")
    external=read("external_list_membership.csv")
    raw=read("raw_observation_admission.csv")
    assert len(links)==296 and len(evidence)==386 and len(external)==3209
    for df,keys in [(links,["group","area","bat","accepted_id"]),
                    (evidence,["group","area","reference_component","SiteCode","bat","accepted_id"]),
                    (external,["group","bat","accepted_id"])]:
        assert not df.duplicated(keys).any()
        assert set(df.accepted_id)<=set(traits.accepted_id)
    def join(df):
        out=df.merge(traits,on="accepted_id",validate="many_to_one",how="left",suffixes=("","_traits"))
        assert len(out)==len(df)
        return out
    L,E,X=map(join,[links,evidence,external])
    L["species_known_to_external"]=L.transfer_category.eq("known_species")
    L.to_csv(OUT/"observed_area_trait_join.csv",index=False)
    E.to_csv(OUT/"reference_site_trait_join.csv",index=False)
    X.to_csv(OUT/"external_membership_trait_join.csv",index=False)
    def summary(q):
        d={"rows":len(q),"distinct_plants":q.accepted_id.nunique()}
        for c in cols:
            d[c+"_rows"]=int(q[c].sum())
            d[c+"_plants"]=q.loc[q[c],"accepted_id"].nunique()
        return d
    def groups(q,key,name):
        out=pd.DataFrame([{key:k,**summary(v)} for k,v in q.groupby(key)])
        out.to_csv(OUT/name,index=False)
        return out
    bycategory=groups(L,"transfer_category","by_transfer_category.csv")
    bybinary=groups(L,"species_known_to_external","by_known_novel_species.csv")
    groups(L,"bat","by_bat.csv");groups(L,"area","by_area.csv");groups(L,"group","by_L2.csv")
    groups(E,"reference_component","by_reference.csv")
    groups(E,"SiteCode","by_site.csv")
    groups(X,"group","external_by_L2.csv")
    # Coverage denominators retain ALL distinct original normalized raw plant names,
    # including unresolved and non-binomial names, on eligible bat/source/site scope.
    mask=bv(raw.primary_admitted)|bv(raw.unresolved_on_eligible_support)
    R=raw[mask].copy()
    unitkeys=["group","area","reference_component","SiteCode","bat"]
    units=[]
    for key,q in R.groupby(unitkeys):
        accepted=set(q.loc[bv(q.matched_accepted),"accepted_id"])
        den=q.plant.nunique()
        row=dict(zip(unitkeys,key))
        row.update(raw_records=len(q),raw_original_names=den,accepted_plants=len(accepted),
                   unresolved_raw_records=int((~bv(q.matched_accepted)).sum()))
        for c in ["has_FRDIAM","has_FRDIAM_excluding_documented_photographs","has_SDIAM","has_SDIAM_nonimputed",
                  "has_HEIGHT","has_fruit_seed_height_nonimputed"]:
            matched=bv(q.matched_accepted)&q.accepted_id.isin(traitids[c])
            nids=len(accepted&traitids[c]);covered_names=q.loc[matched,"plant"].nunique()
            cov=covered_names/den if den else 0
            row[c+"_known_ids"]=nids
            row[c+"_covered_original_names"]=covered_names
            row[c+"_original_name_coverage"]=cov
            row[c+"_observed3_cov50"]=len(accepted)>=3 and cov>=.5
            row[c+"_trait3_cov50"]=nids>=3 and cov>=.5
        units.append(row)
    U=pd.DataFrame(units);U.to_csv(OUT/"evaluation_site_bat_support.csv",index=False)
    # Training support: use external frozen accepted sets; width-covered original names
    # divided by ALL raw names in all safe references outside focal L2 (not precise-only).
    l2=dict(zip(props.LEVEL3_COD,props.LEVEL2_COD.map(lambda v:str(int(float(v))))))
    rr=pd.concat([allraw[["RefCode","SiteCode"]],sites[["RefCode","SiteCode"]]]).drop_duplicates()
    rr=rr.merge(sites[["SiteCode","area","area_status"]],on="SiteCode",validate="many_to_one")
    unsafe=set(rr.loc[rr.area_status!="UNIQUE","RefCode"])
    rg={r:{l2[a] for a in v.area} for r,v in rr[rr.area_status=="UNIQUE"].groupby("RefCode")}
    training=[]
    for (g,bat),m in external.groupby(["group","bat"]):
        banned=unsafe|{r for r,gs in rg.items() if g in gs}
        q=raw[raw.bat.eq(bat)&~raw.RefCode.isin(banned)]
        assert not any(g in rg[r] for r in q.RefCode)
        ids=set(m.accepted_id);den=q.plant.nunique()
        row={"group":g,"bat":bat,"full_frozen_ids":len(ids),"raw_original_names":den,
             "raw_records":len(q),"raw_references":q.reference_component.nunique()}
        for c in ["has_FRDIAM","has_FRDIAM_excluding_documented_photographs","has_SDIAM","has_SDIAM_nonimputed",
                  "has_HEIGHT","has_fruit_seed_height_nonimputed"]:
            good=bv(q.matched_accepted)&q.accepted_id.isin(ids&traitids[c])
            nids=len(ids&traitids[c]);nn=q.loc[good,"plant"].nunique();cov=nn/den if den else 0
            row[c+"_known_ids"]=nids;row[c+"_covered_original_names"]=nn
            row[c+"_original_name_coverage"]=cov
            row[c+"_trait3_cov50"]=nids>=3 and cov>=.5
        training.append(row)
    T=pd.DataFrame(training);T.to_csv(OUT/"training_group_bat_support.csv",index=False)
    # Support intersections only, no trait similarity, means, associations, or fits.
    def footprint(q):
        out={"units":len(q),"bats":q.bat.nunique(),"sites":q.SiteCode.nunique(),
             "references":q.reference_component.nunique(),"areas":q.area.nunique(),"groups":q.group.nunique()}
        n=q.groupby(["group","reference_component","SiteCode"]).bat.nunique()
        n=n[n>=2]
        q2=q.merge(n.rename("eligible_bats").reset_index(),on=["group","reference_component","SiteCode"])
        out["multi_bat"]={"sites":len(n),"potential_pairs":int(sum(x*(x-1)//2 for x in n)),
            "bats":q2.bat.nunique(),"references":q2.reference_component.nunique(),"areas":q2.area.nunique(),
            "groups":q2.group.nunique(),"gate_ge8_L2":q2.group.nunique()>=8,"gate_ge10_bats":q2.bat.nunique()>=10}
        return out
    supports={}
    for c in ["has_FRDIAM","has_FRDIAM_excluding_documented_photographs","has_SDIAM","has_SDIAM_nonimputed",
              "has_HEIGHT","has_fruit_seed_height_nonimputed"]:
        tpass=set(zip(T.loc[T[c+"_trait3_cov50"],"group"],T.loc[T[c+"_trait3_cov50"],"bat"]))
        for rule in ["observed3_cov50","trait3_cov50"]:
            q=U[U[c+"_"+rule]]
            key=c+"_"+rule
            supports[key]={"evaluation_only":footprint(q),
                          "evaluation_and_training":footprint(q[[(g,b) in tpass for g,b in zip(q.group,q.bat)]])}
            q.to_csv(OUT/("eligible_"+key+".csv"),index=False)
    # Separate audit on the B58P qualified-binomial denominator convention.
    # This is still the B63B source/region cohort, not a rerun of B58P effects.
    q_units=[]
    for key,q0 in R.groupby(unitkeys):
        q=q0[q0.plant.map(binomial)]
        accepted=set(q.loc[bv(q.matched_accepted),"accepted_id"])
        den=q.plant.nunique()
        row=dict(zip(unitkeys,key))
        row.update(raw_records=len(q0),qualified_binomial_records=len(q),
                   qualified_binomial_original_names=den,accepted_plants=len(accepted),
                   excluded_nonbinomial_records=len(q0)-len(q),
                   unresolved_binomial_records=int((~bv(q.matched_accepted)).sum()))
        for c in ["has_FRDIAM","has_FRDIAM_excluding_documented_photographs","has_SDIAM","has_SDIAM_nonimputed",
                  "has_HEIGHT","has_fruit_seed_height_nonimputed"]:
            good=bv(q.matched_accepted)&q.accepted_id.isin(traitids[c])
            nids=len(accepted&traitids[c]);nn=q.loc[good,"plant"].nunique()
            cov=nn/den if den else None
            row[c+"_known_ids"]=nids;row[c+"_covered_original_names"]=nn
            row[c+"_qualified_name_coverage"]=cov
            row[c+"_observed3_cov50"]=len(accepted)>=3 and cov is not None and cov>=.5
            row[c+"_trait3_cov50"]=nids>=3 and cov is not None and cov>=.5
        q_units.append(row)
    QU=pd.DataFrame(q_units)
    QU.to_csv(OUT/"evaluation_site_bat_support_qualified_binomial.csv",index=False)
    q_train=[]
    for (g,bat),m in external.groupby(["group","bat"]):
        banned=unsafe|{r for r,gs in rg.items() if g in gs}
        q0=raw[raw.bat.eq(bat)&~raw.RefCode.isin(banned)]
        q=q0[q0.plant.map(binomial)]
        ids=set(m.accepted_id);den=q.plant.nunique()
        row={"group":g,"bat":bat,"full_frozen_ids":len(ids),
             "qualified_binomial_original_names":den,"qualified_binomial_records":len(q),
             "excluded_nonbinomial_records":len(q0)-len(q),
             "raw_references":q.reference_component.nunique()}
        for c in ["has_FRDIAM","has_FRDIAM_excluding_documented_photographs","has_SDIAM","has_SDIAM_nonimputed",
                  "has_HEIGHT","has_fruit_seed_height_nonimputed"]:
            good=bv(q.matched_accepted)&q.accepted_id.isin(ids&traitids[c])
            nids=len(ids&traitids[c]);nn=q.loc[good,"plant"].nunique()
            cov=nn/den if den else None
            row[c+"_known_ids"]=nids;row[c+"_covered_original_names"]=nn
            row[c+"_qualified_name_coverage"]=cov
            row[c+"_trait3_cov50"]=nids>=3 and cov is not None and cov>=.5
        q_train.append(row)
    QT=pd.DataFrame(q_train)
    QT.to_csv(OUT/"training_group_bat_support_qualified_binomial.csv",index=False)
    qualified_supports={}
    for c in ["has_FRDIAM","has_FRDIAM_excluding_documented_photographs","has_SDIAM","has_SDIAM_nonimputed",
              "has_HEIGHT","has_fruit_seed_height_nonimputed"]:
        tpass=set(zip(QT.loc[QT[c+"_trait3_cov50"],"group"],QT.loc[QT[c+"_trait3_cov50"],"bat"]))
        for rule in ["observed3_cov50","trait3_cov50"]:
            q=QU[QU[c+"_"+rule]]
            m=pd.Series([(g,b) in tpass for g,b in zip(q.group,q.bat)],index=q.index,dtype=bool)
            qualified_supports[c+"_"+rule]={"evaluation_only":footprint(q),
                                          "evaluation_and_training":footprint(q[m])}
    # Explicit next-stage admission, not a score: original B63B gates stay in force.
    # Historical uncorrected SDIAM is retained above for audit comparison only.
    frozen_support=read("external_list_support.csv")
    assert not frozen_support.duplicated(["group","bat"]).any()
    frozen_support=frozen_support.set_index(["group","bat"])
    assert bv(R.external_list_admitted).all()
    admission_domains={
        "fruit_width":"has_FRDIAM",
        "fruit_width_excluding_documented_photographs":"has_FRDIAM_excluding_documented_photographs",
        "seed_width_nonimputed":"has_SDIAM_nonimputed",
        "plant_max_vegetative_height":"has_HEIGHT",
        "fruit_seed_width_and_plant_max_height_nonimputed":"has_fruit_seed_height_nonimputed",
    }
    admission=[]
    for label,eval_table,train_table,den_field,cov_suffix in [
        ("ALL_RAW_ORIGINAL_NAMES_CONSERVATIVE_AUDIT",U,T,"raw_original_names","original_name_coverage"),
        ("QUALIFIED_BINOMIAL_ORIGINAL_NAMES",QU,QT,"qualified_binomial_original_names","qualified_name_coverage"),
    ]:
        train_index=train_table.set_index(["group","bat"])
        for domain,c in admission_domains.items():
            for _,r in eval_table.iterrows():
                key=(r["group"],r["bat"])
                t=train_index.loc[key]
                original=frozen_support.loc[key]
                assert original.admitted.casefold()=="true"
                original_gate=(int(original.list_size)>=3 and float(original.coverage)>=.8
                               and int(original.external_refs)>=2)
                assert original_gate
                epass=bool(r[c+"_trait3_cov50"])
                tpass=bool(t[c+"_trait3_cov50"])
                admission.append({
                    **{k:r[k] for k in unitkeys},"domain":domain,"denominator":label,
                    "original_B63B_external_gate_admitted":original_gate,
                    "original_B63B_external_ids":int(original.list_size),
                    "original_B63B_external_mapping_coverage":float(original.coverage),
                    "original_B63B_external_references":int(original.external_refs),
                    "evaluation_accepted_plant_ids":int(r.accepted_plants),
                    "evaluation_trait_plant_ids":int(r[c+"_known_ids"]),
                    "evaluation_covered_original_names":int(r[c+"_covered_original_names"]),
                    "evaluation_original_names_denominator":int(r[den_field]),
                    "evaluation_name_coverage":r[c+"_"+cov_suffix],
                    "training_trait_plant_ids":int(t[c+"_known_ids"]),
                    "training_covered_original_names":int(t[c+"_covered_original_names"]),
                    "training_original_names_denominator":int(t[den_field]),
                    "training_name_coverage":t[c+"_"+cov_suffix],
                    "evaluation_trait3_cov50_admitted":epass,
                    "training_trait3_cov50_admitted":tpass,
                    "joint_trait_support_admitted":original_gate and epass and tpass,
                    "threshold_known_trait_ids":3,"threshold_original_name_coverage":.5,
                    "source_value_interpretation":"compiled_species_attribute_not_direct_specimen_measurement",
                    "effect_scoring":False,
                })
    A=pd.DataFrame(admission)
    assert not A.duplicated(unitkeys+["domain","denominator"]).any()
    A.to_csv(OUT/"support_admission.csv",index=False)
    pair_keys=["denominator","domain","group","area","reference_component","SiteCode"]
    pair_rows=[]
    for key,q in A.groupby(pair_keys,sort=True):
        for (_,left),(_,right) in itertools.combinations(q.sort_values("bat").iterrows(),2):
            pair_rows.append({**dict(zip(pair_keys,key)),"bat_a":left.bat,"bat_b":right.bat,
                "evaluation_pair_admitted":bool(left.evaluation_trait3_cov50_admitted and right.evaluation_trait3_cov50_admitted),
                "training_pair_admitted":bool(left.training_trait3_cov50_admitted and right.training_trait3_cov50_admitted),
                "joint_pair_admitted":bool(left.joint_trait_support_admitted and right.joint_trait_support_admitted),
                "effect_scoring":False})
    pair_columns=pair_keys+["bat_a","bat_b","evaluation_pair_admitted","training_pair_admitted",
                            "joint_pair_admitted","effect_scoring"]
    P=pd.DataFrame(pair_rows,columns=pair_columns)
    P.to_csv(OUT/"pair_support_admission.csv",index=False)
    pair_gate_rows=[]
    for label,den_supports in [("ALL_RAW_ORIGINAL_NAMES_CONSERVATIVE_AUDIT",supports),
                              ("QUALIFIED_BINOMIAL_ORIGINAL_NAMES",qualified_supports)]:
        for domain,c in admission_domains.items():
            q=P[P.denominator.eq(label)&P.domain.eq(domain)&P.joint_pair_admitted]
            expected=den_supports[c+"_trait3_cov50"]["evaluation_and_training"]["multi_bat"]
            assert len(q)==expected["potential_pairs"]
            bats=set(q.bat_a)|set(q.bat_b)
            assert len(bats)==expected["bats"] and q.group.nunique()==expected["groups"]
            pair_gate_rows.append({"denominator":label,"domain":domain,"pair_site_rows":len(q),
                "bats":len(bats),"groups":q.group.nunique(),"references":q.reference_component.nunique(),
                "minimum_broad_groups_unchanged":8,"minimum_focal_bats_unchanged":10,
                "passes_broad_group_count":q.group.nunique()>=8,"passes_focal_bat_count":len(bats)>=10,
                "admit_new_ecological_effect":False})
    pd.DataFrame(pair_gate_rows).to_csv(OUT/"pair_support_gate.csv",index=False)
    photo=[]
    for t,ids in photos.items():
        for pid in sorted(ids):
            m=L[L.accepted_id==pid];e=E[E.accepted_id==pid];p=gprov[(gprov.accepted_id==pid)&(gprov.trait==t)]
            photo.append({"trait":t,"accepted_id":pid,"accepted_name":names.loc[names.accepted_id==pid,"accepted_name"].iloc[0],
                "observed_area_links":len(m),"observed_reference_site_links":len(e),
                "bats":joined(m.bat),"areas":joined(m.area),"reference_components":joined(e.reference_component),
                "source_quality":joined(p.source_quality),"notes":joined(p.source_notes)})
    pd.DataFrame(photo).to_csv(OUT/"photograph_trait_coverage.csv",index=False)
    dry={"accepted_id":"2778713","observed_area_links":int(L.accepted_id.eq("2778713").sum()),
         "observed_reference_site_links":int(E.accepted_id.eq("2778713").sum()),
         "external_membership_rows":int(X.accepted_id.eq("2778713").sum()),
         "fruit_width_retained":True,"seed_width_and_length_status":"GENUS_SUBSTITUTION_QUARANTINED_IN_NEW_ADMISSION_ONLY",
         "original_B58P_values_modified":False}
    L[L.accepted_id.eq("2778713")].to_csv(OUT/"drymonia_observed_links.csv",index=False)
    sourcewarnings={
        "units":"FRDIAM/SDIAM are natural log millimeters; HEIGHT is natural log meters of species maximum stature.",
        "trait3_label":"At least three distinct accepted IDs with compiled source-reported values; this is not evidence of three direct specimen measurements.",
        "finite_zero_and_negative_logs":"Valid transformed values; not missing or nonpositive raw measurements.",
        "sources_columns":"Legacy *_sources columns are not a complete provenance field for expanded traits; use expanded_trait_provenance.csv.",
        "fruit_aggregate_receipt":"Original Pizo aggregation; it does not include all expanded Guerra/Manu values.",
        "GIFT_height":"Species maximum stature, not attached-fruit height or bat feeding height; source record locator not present in this expanded archive.",
        "same_species_traits":"Not co-located/time-matched trait measurements or repeated individual observations.",
        "denominator":"Coverage numerator = distinct original plant names that resolve to accepted IDs with the trait; denominator = all distinct original normalized raw plant names, including unresolved/nonbinomial records, on each evaluation or external-training scope. Distinct name counts are not known total biological plant richness.",
        "baseline_B58P":"Original values unchanged; earlier MMD negatives and support stops retained, no rescue.",
        "Guerra_photo_flags":"Flags ending excluding_documented_photographs exclude only the selected Guerra Source_Quality=Photograph values; they do not establish that all remaining Pizo/Manu values were measured without images.",
        "nonimputed_scope":"The nonimputed flags exclude the documented Drymonia seed substitution only; lack of a corresponding flag in other compilations is not certification of original specimen measurement.",
        "qualified_binomial_denominator":"Separate table: distinct original strict-binomial plant names, including unresolved/ambiguous species names; genus-only and other non-binomial names excluded. B58P denominator convention applied to B63B source support, not an effect rerun.",
    }
    output={"stage":"B64_SUPPORT_ONLY_TRAIT_AUDIT","biological_effect_scoring":False,
        "inputs":{"archive_sha256": PINS,
                  "b58p_archive_sha256": PINS["b58p_expanded_support.zip"],
                  "b63b_files_sha256":{n:hashlib.sha256(archives["b63b_verified_remote.zip"][n]).hexdigest() for n in
                    ["observed_area_food_links.csv","accepted_food_evidence.csv","external_list_membership.csv","raw_observation_admission.csv"]}},
        "all_traits":summary(traits),"observed_area_links":summary(L),"observed_reference_site_links":summary(E),
        "external_membership":summary(X),"by_transfer_category":bycategory.to_dict("records"),
        "by_known_novel_species":bybinary.to_dict("records"),
        "selected_guerra_quality_counts":gprov.groupby(["trait","source_quality"]).size().to_dict(),
        "evaluation_raw_unit_census":footprint(U),"training_group_bat_units":len(T),
        "support_intersections":supports,"drymonia_seed_imputation":dry,
        "support_intersections_denominator":"ALL_RAW_ORIGINAL_NAMES_CONSERVATIVE_AUDIT",
        "qualified_binomial_support_intersections":qualified_supports,
        "admission_tables":{"site_bat_rows":len(A),"candidate_pair_rows":len(P),
                            "qualified_domains":list(admission_domains),"gate_rows":pair_gate_rows,
                            "historical_uncorrected_seed_width_is_not_admitted":True},
        "photograph_adopted_traits":photo,"warnings":sourcewarnings,
        "actual_attached_fruit_height":{"status":"UNKNOWN_NOT_ZERO","available_fields":False},
        "actual_bat_feeding_height":{"status":"UNKNOWN_NOT_ZERO","available_fields":False}}
    output["selected_guerra_quality_counts"]={"/".join(k):v for k,v in output["selected_guerra_quality_counts"].items()}
    (OUT/"support_summary.json").write_text(js(output))
    traits.to_csv(OUT/"trait_source_flags.csv",index=False)
    print(js({"stage":output["stage"],"biological_effect_scoring":False,
              "observed_area_links":len(L),"observed_reference_site_links":len(E),
              "evaluation_raw_units":len(U),"training_group_bat_units":len(T),
              "support_admission_rows":len(A),"candidate_pair_rows":len(P),
              "qualified_binomial_pair_gates":[r for r in pair_gate_rows
                  if r["denominator"]=="QUALIFIED_BINOMIAL_ORIGINAL_NAMES"]}))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_root",type=Path,help="Directory containing the six frozen source ZIPs")
    parser.add_argument("output",type=Path,help="Directory for reproducible support audit outputs")
    args=parser.parse_args()
    main(args.input_root,args.output)
