"""B63B held-region food-taxonomic identity; descriptive correct-vs-swapped test."""
from __future__ import annotations
import argparse
from collections import defaultdict
import hashlib
import io
import itertools
import json
from pathlib import Path
import re
import unicodedata
import zipfile
import numpy as np
import pandas as pd

PROTOCOL_COMMIT = "fe4b6dafda0c33d118cf7582b8f593421c95d47c"
PINS = {
    "b63a": "2150444421fda1d58da629ad9571d15948624d0ed2810d7de9c635297c11aa55",
    "b58f": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "neobat": "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
    "b59b": "dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90",
}
VARIANTS = (
    "primary", "novel_species_both_lists", "native_only_observed",
    "equal_observed_genus", "at_least_two_observed_species", "b63a_primary_support",
)

def require(ok, message):
    if not bool(ok):
        raise ValueError(message)

def norm(x):
    return " ".join(str(x).strip().casefold().replace("_", " ").split())

def binomial(x):
    return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+", x)) and not x.endswith(
        (" sp", " spp", " cf", " aff", " indet"))

def bkey(x):
    return " ".join(re.sub(r"[^\w\s]", " ", unicodedata.normalize("NFKC", x).casefold()).split())

def boolv(s):
    v = s.astype(str).str.casefold()
    require(v.isin(["true", "false"]).all(), "explicit boolean")
    return v.eq("true")

def joined(v):
    return "|".join(sorted(set(map(str, v))))

def sha(b):
    return hashlib.sha256(b).hexdigest()

def dumps(v, indent=None):
    return json.dumps(v, ensure_ascii=False, allow_nan=False, indent=indent,
                      default=lambda x: x.item() if isinstance(x, np.generic) else str(x))

def member(z, name):
    a = [p for p in z.namelist() if p.endswith(name)]
    require(len(a) == 1, "unique member " + name)
    return z.read(a[0])

def tab(z, name, **kw):
    return pd.read_csv(io.BytesIO(member(z, name)), dtype=str, keep_default_na=False, **kw)

def load(root, name):
    b = (root / (name + ".zip")).read_bytes()
    require(sha(b) == PINS[name], name + " archive pin")
    z = zipfile.ZipFile(io.BytesIO(b))
    require(z.testzip() is None, name + " CRC")
    return z

def cover(observed, predicted, tax, rank, equal_taxa=False):
    require(observed and predicted, "nonempty observed and predicted sets")
    values = [tax[p][rank] for p in sorted(observed)]
    if equal_taxa:
        values = sorted(set(values))
    known = {tax[p][rank] for p in predicted}
    return sum(v in known for v in values) / len(values)

def paired_scores(oa, ob, la, lb, tax, equal_genus=False):
    out = {}
    for rank in ["species", "genus", "family"]:
        eq = equal_genus and rank == "genus"
        aa = cover(oa, la, tax, rank, eq)
        ab = cover(oa, lb, tax, rank, eq)
        bb = cover(ob, lb, tax, rank, eq)
        ba = cover(ob, la, tax, rank, eq)
        out[rank + "_correct"] = .5 * (aa + bb)
        out[rank + "_swapped"] = .5 * (ab + ba)
        out[rank + "_delta"] = .5 * (aa + bb - ab - ba)
    return out

def self_test():
    tax = {
        "f0": {"species":"f0", "genus":"ficus", "family":"moraceae"},
        "f1": {"species":"f1", "genus":"ficus", "family":"moraceae"},
        "f2": {"species":"f2", "genus":"ficus", "family":"moraceae"},
        "p0": {"species":"p0", "genus":"piper", "family":"piperaceae"},
        "p1": {"species":"p1", "genus":"piper", "family":"piperaceae"},
    }
    a, b, la, lb = {"f1","f2"}, {"p1"}, {"f0"}, {"p0"}
    m = paired_scores(a,b,la,lb,tax)
    require(m["species_delta"] == 0 and m["genus_delta"] == 1, "novel species same genus test")
    require(paired_scores(b,a,la,lb,tax)["genus_delta"] == -1, "swap observations reverses contrast")
    require(paired_scores(b,a,lb,la,tax)["genus_delta"] == 1, "reciprocal pair symmetry")
    m = paired_scores(a,b,la|lb,la|lb,tax)
    require(m["genus_correct"] == 1 and m["genus_delta"] == 0, "ubiquitous pooled genera no identity")
    require(paired_scores(a,a,la,lb,tax)["genus_delta"] == 0, "identical observed sets cancel")
    # A richer observed genus must not receive extra weight in the fixed sensitivity.
    require(np.isclose(cover({"f1","f2","p1"},la,tax,"genus"),2/3)
            and cover({"f1","f2","p1"},la,tax,"genus",True)==.5, "observed genus weighting")
    require(not ((a|b) & (la|lb)), "novel-species domain independent of observed alignment")
    empty = empty_variant_summaries()
    require(set(empty)==set(VARIANTS) and all(
        x["status"]=="NO_OBSERVED_SUPPORT" and x["pair_site_rows"]==0 for x in empty.values()
    ), "all prespecified zero-support sensitivities retained")
    return 8

def prepare(root, out):
    z = {name: load(root,name) for name in PINS}
    raw = tab(z["neobat"], "NeoBat_Interactions_Records.csv", encoding="latin-1")
    sites_raw = tab(z["neobat"], "NeoBat_Interactions_Sites.csv", encoding="latin-1")
    refs = tab(z["neobat"], "NeoBat_Interactions_References.csv", encoding="latin-1")
    extracted = tab(z["neobat"], "neobat_binomial_interactions.csv")
    ledger = tab(z["b58f"], "resource_source_ledger.csv")
    sites = tab(z["b58f"], "site_botanical_area.csv")
    names = tab(z["b58f"], "plant_name_resolution.csv")
    native = tab(z["b58f"], "plant_native_areas.csv")
    current = tab(z["b58f"], "plant_current_areas.csv")
    props = tab(z["b59b"], "botanical_area_properties.csv")
    prior_raw = tab(z["b63a"], "raw_observation_admission.csv")
    prior_units = tab(z["b63a"], "frozen_portfolios.csv")
    prior_result = json.loads(member(z["b63a"], "result.json"))
    require(len(raw)==2571 and len(sites)==200 and len(extracted)==len(ledger)==1840, "source census")
    require(raw.IDCode.is_unique and sites.SiteCode.is_unique and refs.RefCode.is_unique, "source identity")
    raw["bat"] = raw.CurrentBatSpecies.map(norm)
    raw["plant"] = raw.CurrentPlantSpecies.map(norm)
    cols = ["bat","plant","Interaction","RefCode","SiteCode","PlantFamily"]
    got = raw.loc[raw.bat.map(binomial)&raw.plant.map(binomial),cols].sort_values(cols).reset_index(drop=True)
    require(got.equals(extracted.sort_values(cols).reset_index(drop=True)), "raw 1840 extraction replay")
    require(got.equals(ledger[cols].sort_values(cols).reset_index(drop=True)), "ledger linkage replay")
    l2 = dict(zip(props.LEVEL3_COD,props.LEVEL2_COD.map(lambda x:str(int(float(x))))))
    area_names = dict(zip(props.LEVEL3_COD,props.LEVEL3_NAM))
    rr = pd.concat([raw[["RefCode","SiteCode"]],sites[["RefCode","SiteCode"]]]).drop_duplicates()
    rr = rr.merge(sites[["SiteCode","area","area_status"]],on="SiteCode",how="left",validate="many_to_one")
    require(rr.area_status.notna().all(), "all reference geography linked")
    unsafe = set(rr.loc[rr.area_status.ne("UNIQUE"),"RefCode"])
    groups = {r:{l2[a] for a in q.area} for r,q in rr[rr.area_status.eq("UNIQUE")].groupby("RefCode")}
    refs["key"] = refs.Reference.map(bkey)
    require(refs.key.ne("").all() and set(raw.RefCode)<=set(refs.RefCode), "complete bibliography")
    aliases = {r:min(q.RefCode) for _,q in refs.groupby("key") for r in q.RefCode}
    ledger["bat"] = ledger.bat.map(norm)
    ledger = ledger[ledger.Interaction.eq("Frugivory") & boolv(ledger.bat_range_match)
                    & ledger.range_family.eq("Phyllostomidae") & ~ledger.RefCode.isin(unsafe)].copy()
    native_map = {p:set(q.area) for p,q in native.groupby("accepted_id")}
    native_pairs = set(zip(native.accepted_id,native.area))
    current_pairs = set(zip(current.accepted_id,current.area))
    require(native_pairs <= current_pairs, "native subset of current")
    accepted = names[names.status.eq("matched")][["accepted_id","accepted_name","family"]].drop_duplicates()
    require(accepted.accepted_id.is_unique, "unique accepted species taxonomy")
    tax = {r.accepted_id:{"species":r.accepted_id,"genus":norm(r.accepted_name).split()[0],
                         "family":norm(r.family),"accepted_name":r.accepted_name} for r in accepted.itertuples()}
    require(all(t["genus"] and t["family"] for t in tax.values()), "accepted genus/family complete")

    obs = raw[raw.Interaction.eq("Frugivory")].merge(
        sites[["SiteCode","area","area_status","Precision"]],on="SiteCode",validate="many_to_one"
    ).merge(names,left_on="plant",right_on="input_plant",how="left",validate="many_to_one").fillna("")
    obs["group"] = obs.area.map(l2).fillna("")
    obs["reference_component"] = obs.RefCode.map(aliases)
    obs["mapped_fruit_bat"] = obs.bat.isin(set(ledger.bat))
    obs["matched_accepted"] = obs.status.eq("matched") & obs.accepted_id.ne("") & obs.plant.map(binomial)
    obs["precise"] = obs.Precision.map(norm).eq("precise")
    obs["unsafe_reference"] = obs.RefCode.isin(unsafe)
    replay_cols = ["IDCode","bat","plant","RefCode","SiteCode","area","area_status",
                   "Precision","status","accepted_id","accepted_name","family","group","reference_component"]
    require(obs[replay_cols].sort_values("IDCode").reset_index(drop=True).equals(
        prior_raw[replay_cols].sort_values("IDCode").reset_index(drop=True)), "B63A original observation join replay")
    lists, train_refs, train_components = {}, {}, {}
    audit, membership = [], []
    for g in sorted(set(obs.loc[obs.area_status.eq("UNIQUE"),"group"])):
        ban = unsafe | {r for r,gs in groups.items() if g in gs}
        ext = ledger[~ledger.RefCode.isin(ban)]
        require(not any(g in groups[r] for r in ext.RefCode), "entire held-region reference exclusion")
        train_refs[g] = set(ext.RefCode)
        train_components[g] = {aliases[r] for r in ext.RefCode}
        for b,q in ext.groupby("bat"):
            good = q[q.status.eq("matched") & q.accepted_id.isin(native_map)]
            ids = set(good.accepted_id)
            cov = good.plant.nunique()/q.plant.nunique()
            nr = good.RefCode.nunique()
            ok = len(ids)>=3 and cov>=.8 and nr>=2
            audit.append({"group":g,"bat":b,"list_size":len(ids),"coverage":cov,
                          "external_refs":nr,"admitted":ok,"reference_codes":joined(good.RefCode)})
            if ok:
                lists[(g,b)] = ids
                for p in sorted(ids):
                    membership.append({"group":g,"bat":b,"accepted_id":p,
                                       **{k:tax[p][k] for k in ["accepted_name","genus","family"]},
                                       "source_refs":joined(good.loc[good.accepted_id.eq(p),"RefCode"])})
    obs["external_list_admitted"] = [(g,b) in lists for g,b in zip(obs.group,obs.bat)]
    obs["alias_collision"] = [comp in train_components.get(g,set())
                              for g,comp in zip(obs.group,obs.reference_component)]
    obs["safe_geography"] = obs.area_status.eq("UNIQUE") & ~obs.unsafe_reference & ~obs.alias_collision
    obs["primary_admitted"] = (obs.mapped_fruit_bat & obs.safe_geography & obs.precise
                               & obs.matched_accepted & obs.external_list_admitted)
    obs["unresolved_on_eligible_support"] = (obs.mapped_fruit_bat & obs.safe_geography & obs.precise
                                           & obs.external_list_admitted & ~obs.matched_accepted)
    oldkeys = set(zip(prior_units.loc[prior_units.lineage.eq("new_world"),"area"],
                      prior_units.loc[prior_units.lineage.eq("new_world"),"bat"]))
    obs["b63a_primary_portfolio"] = [(a,b) in oldkeys for a,b in zip(obs.area,obs.bat)]
    obs["checklist_status"] = ["unresolved" if not good else "native" if (p,a) in native_pairs else
                               "current_not_native" if (p,a) in current_pairs else "no_current_listing"
                               for p,a,good in zip(obs.accepted_id,obs.area,obs.matched_accepted)]
    test = obs[obs.primary_admitted].copy()
    for r in test.itertuples():
        require(r.group in groups[r.RefCode] and r.RefCode not in train_refs[r.group]
                and r.reference_component not in train_components[r.group], "test/train separation")
    oldgot = test[test.b63a_primary_portfolio]
    oldwant = prior_raw[boolv(prior_raw.primary_admitted)&boolv(prior_raw.matched_accepted)]
    require(set(oldgot.IDCode)==set(oldwant.IDCode) and len(oldgot)==369, "B63A 369 accepted row replay")
    oldmeans = []
    for (a,b),q in oldgot.groupby(["area","bat"]):
        g = q.group.iloc[0]
        o = set(q.accepted_id)
        f = lists[(g,b)]
        local = {p for p in f if (p,a) in native_pairs}
        oldmeans.append((len(o&local)/len(o),len(o&f)/len(o)))
    oldtarget = prior_result["new_world"]["primary_precise"]["all_positive_portfolio_context"]
    require(len(oldmeans)==47 and np.allclose(np.mean(oldmeans,axis=0),[
        oldtarget["local_observed_set_coverage_equal_unit"],
        oldtarget["full_observed_set_coverage_equal_unit"]],atol=1e-12), "B63A 47-unit coverage replay")
    require(len(test)==389 and test.bat.nunique()==15 and test.SiteCode.nunique()==52
            and test.RefCode.nunique()==51 and test.area.nunique()==14 and test.group.nunique()==6,
            "prescore observed-support census replay")
    obs.to_csv(out/"raw_observation_admission.csv",index=False)
    pd.DataFrame(audit).to_csv(out/"external_list_support.csv",index=False)
    pd.DataFrame(membership).to_csv(out/"external_list_membership.csv",index=False)
    return test, obs, lists, tax, native_pairs, area_names, refs, sites_raw, {
        "archives":PINS,"raw_binomial_replay":1840,"b63a_accepted_rows_replay":369,
        "b63a_units_replay":47,"unsafe_references":len(unsafe),
        "exact_bibliographic_alias_components":sum(len(q)>1 for _,q in refs.groupby("key")),
        "synthetic_checks":self_test(),
    }


METRICS = [rank+"_"+part for rank in ["species","genus","family"]
           for part in ["correct","swapped","delta"]]

def weights(q, by_group=True):
    require(len(q)>0, "nonempty comparison support")
    if by_group:
        w = (1/q.group.nunique()
             /q.groupby("group").reference_component.transform("nunique")
             /q.groupby(["group","reference_component"]).SiteCode.transform("nunique")
             /q.groupby(["group","reference_component","SiteCode"]).pair_id.transform("size"))
    else:
        w = (1/q.reference_component.nunique()
             /q.groupby("reference_component").SiteCode.transform("nunique")
             /q.groupby(["reference_component","SiteCode"]).pair_id.transform("size"))
    require(np.isclose(w.sum(),1,atol=1e-12), "source/site/pair weight closure")
    return w.to_numpy(float)

def summarize(q):
    if not len(q):
        return {"status":"NO_OBSERVED_SUPPORT","pair_site_rows":0}
    q=q.reset_index(drop=True)
    require(not q.pair_id.duplicated().any(), "one comparison per source site bat pair")
    w=weights(q)
    v=q[METRICS].to_numpy(float)
    require(np.isfinite(v).all() and (abs(q.genus_delta)<=1+1e-12).all(), "finite bounded scores")
    require(np.allclose(q.genus_correct-q.genus_swapped,q.genus_delta,atol=1e-12),
            "paired contrast closure")
    bats=set(q.a)|set(q.b)
    return {
        "status":"DESCRIPTIVE_HELD_REGION_TRANSFER",
        "pair_site_rows":len(q),"unique_bat_pairs":q.bat_pair.nunique(),"bats":len(bats),
        "bat_genera":len({b.split()[0] for b in bats}),
        "references":q.reference_component.nunique(),"sites":q.SiteCode.nunique(),
        "source_sites":len(q[["reference_component","SiteCode"]].drop_duplicates()),
        "areas":q.area.nunique(),"groups":q.group.nunique(),
        "mean":dict(zip(METRICS,(w@v).tolist())),
        "equal_reference_mean":dict(zip(METRICS,(weights(q,False)@v).tolist())),
        "equal_pair_site_mean":dict(zip(METRICS,v.mean(0).tolist())),
        "genus_direction_weight":{
            "positive":float(w@(q.genus_delta>1e-12)),
            "negative":float(w@(q.genus_delta < -1e-12)),
            "zero":float(w@(abs(q.genus_delta)<=1e-12)),
        },
        "test_observed_species_per_side_mean":float(w@((q.a_observed_species+q.b_observed_species)/2)),
    }

def empty_variant_summaries():
    return {variant:summarize(pd.DataFrame()) for variant in VARIANTS}

def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    test,raw,lists,tax,native_pairs,area_names,refs,sites,checks=prepare(root,out)
    refs_map=dict(zip(refs.RefCode,refs.Reference))
    site_info=sites.set_index("SiteCode")
    evidence=[]
    ekeys=["group","area","reference_component","SiteCode","bat","accepted_id"]
    for key,q in test.groupby(ekeys,sort=True):
        g,area,comp,site,bat,p=key
        evidence.append(dict(zip(ekeys,key)) | {
            "accepted_name":tax[p]["accepted_name"],"plant_genus":tax[p]["genus"],
            "plant_family":tax[p]["family"],"checklist_status":q.checklist_status.iloc[0],
            "original_IDCodes":joined(q.IDCode),"RefCodes":joined(q.RefCode),
            "original_plant_names":joined(q.CurrentPlantSpecies),
            "reference_text":" | ".join(refs_map[r] for r in sorted(set(q.RefCode))),
            "locality":site_info.loc[site,"Locality"],
            "sampling_method":site_info.loc[site,"SamplingMethod"],
            "source_rows":len(q),"b63a_primary_portfolio":bool(q.b63a_primary_portfolio.iloc[0]),
        })
    evidence=pd.DataFrame(evidence)
    require(not evidence.duplicated(ekeys).any(), "deduplicated accepted food evidence")
    evidence.to_csv(out/"accepted_food_evidence.csv",index=False)

    rows=[]
    allsites=[]
    for (g,area,ref,site),q in test.groupby(["group","area","reference_component","SiteCode"],sort=True):
        observed={b:set(t.accepted_id) for b,t in q.groupby("bat")}
        oldsupport={b:bool(t.b63a_primary_portfolio.iloc[0]) for b,t in q.groupby("bat")}
        allsites.append({
            "group":g,"area":area,"reference_component":ref,"SiteCode":site,
            "bats":len(observed),"accepted_food_species":q.accepted_id.nunique(),
            "potential_pairs":len(observed)*(len(observed)-1)//2,
            "source_rows":len(q),"species":joined(observed),
        })
        for a,b in itertools.combinations(sorted(observed),2):
            oa,ob=observed[a],observed[b]
            la,lb=lists[(g,a)],lists[(g,b)]
            union=la|lb
            novel_a,novel_b=oa-union,ob-union
            native_a={p for p in oa if (p,area) in native_pairs}
            native_b={p for p in ob if (p,area) in native_pairs}
            genus_a,genus_b=a.split()[0],b.split()[0]
            base={
                "pair_id":f"{ref}:{site}:{a}|{b}",
                "group":g,"area":area,"area_name":area_names[area],
                "reference_component":ref,"SiteCode":site,
                "a":a,"b":b,"bat_pair":a+"|"+b,
                "a_genus":genus_a,"b_genus":genus_b,
                "bat_genus_pair":"|".join(sorted([genus_a,genus_b])),
                "same_bat_genus":genus_a==genus_b,
                "a_full_list_species":len(la),"b_full_list_species":len(lb),
                "a_full_list_genera":len({tax[p]["genus"] for p in la}),
                "b_full_list_genera":len({tax[p]["genus"] for p in lb}),
                "b63a_primary_portfolio_pair":oldsupport[a] and oldsupport[b],
                "a_all_observed_ids":joined(oa),"b_all_observed_ids":joined(ob),
            }
            variants=[
                ("primary",oa,ob,False),
                ("novel_species_both_lists",novel_a,novel_b,False),
                ("native_only_observed",native_a,native_b,False),
                ("equal_observed_genus",oa,ob,True),
            ]
            if len(oa)>=2 and len(ob)>=2:
                variants.append(("at_least_two_observed_species",oa,ob,False))
            if oldsupport[a] and oldsupport[b]:
                variants.append(("b63a_primary_support",oa,ob,False))
            for variant,va,vb,equal_g in variants:
                if not va or not vb:
                    continue
                if variant=="novel_species_both_lists":
                    require(not (va|vb)&union, "novel response contains no species in either training list")
                score=paired_scores(va,vb,la,lb,tax,equal_g)
                rows.append({
                    **base,"variant":variant,
                    "a_observed_species":len(va),"b_observed_species":len(vb),
                    "a_observed_ids":joined(va),"b_observed_ids":joined(vb),
                    **score,
                })
    pd.DataFrame(allsites).to_csv(out/"site_support.csv",index=False)
    paired=pd.DataFrame(rows)
    require(not paired.duplicated(["variant","pair_id"]).any(), "comparison variant uniqueness")
    primary=paired[paired.variant.eq("primary")].copy()
    require(len(primary)==90 and primary.SiteCode.nunique()==26 and primary.reference_component.nunique()==26
            and len(set(primary.a)|set(primary.b))==14 and primary.area.nunique()==10
            and primary.group.nunique()==4, "prescore paired support replay")
    paired["original_variant_weight"]=np.nan
    for variant,q in paired.groupby("variant"):
        paired.loc[q.index,"original_variant_weight"]=weights(q)
    require(paired.original_variant_weight.notna().all(), "all output weights")
    paired.to_csv(out/"paired_transfer.csv",index=False)

    summaries=empty_variant_summaries()
    group_rows=[]
    source_rows=[]
    leave_rows=[]
    for variant,q in paired.groupby("variant",sort=True):
        summaries[variant]=summarize(q)
        for g,t in q.groupby("group"):
            s=summarize(t)
            group_rows.append({"variant":variant,"group":g,
                               **{k:s[k] for k in ["pair_site_rows","unique_bat_pairs","bats","references","sites","areas"]},
                               **s["mean"]})
        for ref,t in q.groupby("reference_component"):
            s=summarize(t)
            source_rows.append({"variant":variant,"reference_component":ref,"groups":joined(t.group),
                                "sites":joined(t.SiteCode),"pair_site_rows":len(t),**s["mean"]})
        for g in sorted(set(q.group)):
            t=q[q.group.ne(g)]
            if len(t):
                s=summarize(t)
                leave_rows.append({"variant":variant,"omitted_type":"L2","omitted":g,
                                   "pair_site_rows":len(t),**s["mean"]})
        for ref in sorted(set(q.reference_component)):
            t=q[q.reference_component.ne(ref)]
            if len(t):
                s=summarize(t)
                leave_rows.append({"variant":variant,"omitted_type":"reference","omitted":ref,
                                   "pair_site_rows":len(t),**s["mean"]})
    strata={
        "same_bat_genus":summarize(primary[primary.same_bat_genus]),
        "different_bat_genera":summarize(primary[~primary.same_bat_genus]),
    }
    for variant in ["primary","novel_species_both_lists","native_only_observed"]:
        q=paired[paired.variant.eq(variant)]
        summaries[variant]["bat_genus_strata"]={
            "same":summarize(q[q.same_bat_genus]),
            "different":summarize(q[~q.same_bat_genus]),
        }
    pd.DataFrame(group_rows).to_csv(out/"group_transfer.csv",index=False)
    pd.DataFrame(source_rows).to_csv(out/"reference_transfer.csv",index=False)
    pd.DataFrame(leave_rows).to_csv(out/"leave_source_transfer.csv",index=False)
    gp_rows=[]
    for pair,q in primary.groupby("bat_genus_pair"):
        s=summarize(q)
        gp_rows.append({"bat_genus_pair":pair,**{k:v for k,v in s.items()
                        if k not in ["mean","equal_reference_mean","equal_pair_site_mean","genus_direction_weight"]},
                        **s["mean"]})
    pd.DataFrame(gp_rows).to_csv(out/"bat_genus_pair_transfer.csv",index=False)

    # Species/genus/family partition: positive recorded IDs only, same response support at all ranks.
    area_rows=[]
    link_rows=[]
    for (g,area,bat),q in test.groupby(["group","area","bat"]):
        o=set(q.accepted_id)
        ls=lists[(g,bat)]
        gs={tax[p]["genus"] for p in ls}
        fs={tax[p]["family"] for p in ls}
        categories=defaultdict(int)
        for p in sorted(o):
            category=("known_species" if p in ls else "new_species_known_genus" if tax[p]["genus"] in gs else
                      "new_genus_known_family" if tax[p]["family"] in fs else "unknown_family")
            categories[category]+=1
            qp=q[q.accepted_id.eq(p)]
            link_rows.append({
                "group":g,"area":area,"area_name":area_names[area],"bat":bat,
                "accepted_id":p,"accepted_name":tax[p]["accepted_name"],"plant_genus":tax[p]["genus"],
                "plant_family":tax[p]["family"],"transfer_category":category,
                "checklist_status":qp.checklist_status.iloc[0],
                "RefCodes":joined(qp.RefCode),"SiteCodes":joined(qp.SiteCode),
                "original_IDCodes":joined(qp.IDCode),
            })
        require(sum(categories.values())==len(o), "taxonomic partition closure")
        area_rows.append({
            "group":g,"area":area,"area_name":area_names[area],"bat":bat,
            "observed_species":len(o),"observed_references":q.reference_component.nunique(),
            "observed_sites":q.SiteCode.nunique(),"full_list_species":len(ls),
            **{c:categories[c] for c in ["known_species","new_species_known_genus",
                                       "new_genus_known_family","unknown_family"]},
            **{rank+"_coverage":cover(o,ls,tax,rank) for rank in ["species","genus","family"]},
            "b63a_primary_portfolio":bool(q.b63a_primary_portfolio.iloc[0]),
        })
    areas=pd.DataFrame(area_rows)
    links=pd.DataFrame(link_rows)
    require(len(areas)==51, "all observed area-bat support")
    require((areas.species_coverage<=areas.genus_coverage+1e-12).all()
            and (areas.genus_coverage<=areas.family_coverage+1e-12).all(), "expected mechanical coarsening")
    areas.to_csv(out/"observed_area_taxonomy.csv",index=False)
    links.to_csv(out/"observed_area_food_links.csv",index=False)
    coverage={
        "units":len(areas),"bats":areas.bat.nunique(),"areas":areas.area.nunique(),"groups":areas.group.nunique(),
        "equal_unit_mean":{rank:float(areas[rank+"_coverage"].mean()) for rank in ["species","genus","family"]},
        "unique_unit_plant_links":len(links),
        "partition_counts":links.transfer_category.value_counts().to_dict(),
        "interpretation":"Raw coarsening coverage is mechanically nondecreasing; not primary evidence for diet identity.",
    }
    for rank in ["species","genus","family"]:
        coverage.setdefault("by_group",{})[rank]={g:float(q[rank+"_coverage"].mean()) for g,q in areas.groupby("group")}
    safe=raw[raw.mapped_fruit_bat & raw.safe_geography & raw.precise & raw.matched_accepted]
    census={
        "safe_precise_accepted_rows_before_list_gate":len(safe),
        "safe_precise_bats_before_list_gate":safe.bat.nunique(),
        "eligible_test_raw_rows":len(test),"eligible_bats":test.bat.nunique(),
        "eligible_sites":test.SiteCode.nunique(),"eligible_reference_components":test.reference_component.nunique(),
        "eligible_areas":test.area.nunique(),"eligible_groups":test.group.nunique(),
        "unresolved_raw_rows_on_eligible_bat_geography":int(raw.unresolved_on_eligible_support.sum()),
        "primary_comparison_reference_components":primary.reference_component.nunique(),
        "single_bat_sites_retained_in_coverage_only":int(sum(s["bats"]==1 for s in allsites)),
    }
    result={
        "stage":"B63B","protocol_commit":PROTOCOL_COMMIT,
        "status":"DESCRIPTIVE_TAXONOMIC_TRANSFER_EXECUTED",
        "effect_fitting":False,"p_values_computed":False,
        "integrity":checks,"source_support":census,
        "variants":summaries,"primary_bat_genus_strata":strata,
        "group_primary":[r for r in group_rows if r["variant"]=="primary"],
        "group_novel_species":[r for r in group_rows if r["variant"]=="novel_species_both_lists"],
        "leave_primary":[r for r in leave_rows if r["variant"]=="primary"],
        "all_observed_area_taxonomy":coverage,
        "limits":(
            "Four held broad regions; descriptive same-source/site positive-record discrimination. "
            "No iid pair inference, measured plant availability, real preference, functional equivalence, "
            "replacement after loss, feeding height or vertical access. Same-genus bat strata remain separate. "
            "Species/genus raw coverage difference alone is arithmetic coarsening. "
            "Prior B62 empirical dependency and prior wing support gates unchanged."
        ),
        "output_sha256":{},
    }
    for p in sorted(out.glob("*.csv")):
        result["output_sha256"][p.name]=sha(p.read_bytes())
    (out/"result.json").write_text(dumps(result,2),encoding="utf8")
    print("B63B_RESULT",dumps(result),flush=True)
    print("B63B_BAT_GENUS_PAIRS",dumps(gp_rows),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path,nargs="?")
    parser.add_argument("out",type=Path,nargs="?")
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args()
    if args.self_test:
        print("B63B_SELF_TEST",self_test())
    else:
        require(args.root is not None and args.out is not None,"root and out required")
        main(args.root,args.out)


