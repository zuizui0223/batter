"""V43 source-level trait-gap diagnosis and exact 64-subset feasibility."""
from pathlib import Path
from collections import Counter
import hashlib,io,itertools,json,os,zipfile
import numpy as np,pandas as pd
import macro_fd_v38_biotime_admission as b
import macro_fd_v34_global_sensory_geography as q
import macro_fd_v32_regional_pool_transfer as v
from combine_v6b_coverage import present
OUT=Path("macro_fd_v43_result.json")
TMP=Path("v43_inputs")
MIRROR="7aa15c40f90479818361ce6ffdb194dc65c11484"
PINS={"data/Metadata/Taxon.csv":(3511,"75be1c4e9884a559654cea8a4a11c831bf35f494"),"data/Metadata/Trait_description.csv":(19195,"22cd0cc9489061f267afc38a4059775b775c5c50"),"data/Traits/morphology.csv":(187365,"6de88191d5127f08bd33e03066ddf185470a2f3c"),"data/Traits/acoustic_signature.csv":(410816,"5d1a96325b433de5b714a8a149c4851ca8548a42"),"data/Traits/diet.csv":(116527,"c9367bd661ffdfee81b805ebd140aad367d8b928"),"data/Traits/foraging_habitat.csv":(371925,"81ca19bb8844722a6303bcc6508b514d33d35cea")}
MAP=dict(zip("barbar eptser hypsav minsch nyclei nycnoc pipkuh pipnat pippip pippyg rhifer tadten vesmur".split(),"barbastella_barbastellus eptesicus_serotinus hypsugo_savii miniopterus_schreibersii nyctalus_leisleri nyctalus_noctula pipistrellus_kuhlii pipistrellus_nathusii pipistrellus_pipistrellus pipistrellus_pygmaeus rhinolophus_ferrumequinum tadarida_teniotis vespertilio_murinus".split()))
def save(o):OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=q.numpy_scalar)+"\n");print("V43_STAGE",o["status"],flush=True)
def artifact(id,n,sha,member,msha,o):
    p=TMP/f"{id}.zip";r={}
    b.public_get(f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{id}/zip",p,4*1024**2,r,n,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
    assert r["sha256"]==sha
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None;raw=z.read(member)
    assert b.digest(raw)==msha
    r["member_sha256"]=msha;o.setdefault("receipts",{})[str(id)]=r
    return json.loads(raw)
def oracle(s,joint,joint2):
    ix={c[2:]:i for i,c in enumerate(s["occurrence_columns"])}
    base={k for k,n in MAP.items() if n in joint};alt={k for k,n in MAP.items() if n in joint2}
    miss=sorted(set(MAP)-base);assert len(base)==7 and len(alt)==10 and len(miss)==6
    def count(use,groups):
        def ok(p):
            m=sum(int(p[ix[k]]) for k in use);den=sum(int(p[ix[k]]) for k in MAP)
            if groups:den+=sum(int(p[ix[k]]) for k in ("lmyo","smyo","plesp"))
            return m>=5 and 2*m>=den
        ns=sum(v for k,v in s["pattern_counts"].items() if ok(k))
        blocks={g:sum(any(ok(k) and v>0 for k,v in x.items()) for x in h) for g,h in s["anonymous_block_pattern_histograms"].items()}
        return {"sites":ns,"blocks":blocks,"pass":ns>=60 and min(blocks.values())>=10}
    rows=[]
    for n in range(7):
        for add in itertools.combinations(miss,n):
            use=base|set(add);rows.append({"added":list(add),"exact":count(use,False),"including_groups":count(use,True)})
    assert rows[0]["exact"]["sites"]==11 and rows[0]["including_groups"]["sites"]==9 and count(alt,False)["sites"]==92
    return {"base":sorted(base),"missing":miss,"scenarios":rows}
def direct_tables(o):
    tables={}
    for path,(n,sha) in PINS.items():
        r={};p=TMP/Path(path).name
        b.public_get(f"https://raw.githubusercontent.com/J4SJA/ClimBatsApp/{MIRROR}/{path}",p,2*1024**2,r,n)
        raw=p.read_bytes();assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==sha
        r["git_blob"]=sha;o.setdefault("eurobat_sources",{})[path]=r
        d=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False,encoding="utf-8-sig")
        tables[Path(path).stem]=d
    return tables
def numeric(s,trait,unit):
    a=s.loc[s.verbatimTraitName.eq(trait)&s.verbatimTraitUnit.eq(unit)].copy()
    a["num"]=pd.to_numeric(a.verbatimTraitValue,errors="coerce");return a[np.isfinite(a.num)&a.num.gt(0)]
def record(d,fields):
    return d[fields].to_dict("records")
def main():
    o={"status":"START","stage":"V43 exact Torino trait source audit","limits":["no trait imputation","formula indices are not physical wing traits","no ecological fit"]}
    TMP.mkdir(exist_ok=True);b.TMP=TMP
    try:
        joint,ranges=b.roster(o)
        s=artifact(15317733747,166015,"ccd7a4ebc9a8f476a28d8f67ecd123dbd3318726368afa08e3465099d1f717dd","macro_fd_v42_result.json","b5062f7d49ca7b8be77cb0e2850c1603fda64ab7b54672e342fb1bc96e28d4c6",o)["sites"]
        j=artifact(15311020232,26475,"94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143","macro_fd_v34_result.json","2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1",o)
        joint2=set(j["roster"]["joint_names"]);o["oracle"]=oracle(s,joint,joint2)
        o["status"]="ORACLE_VERIFIED";save(o)
        a=q.source(o);w=q.wing(o);aa,bb,_=v.acquire(o);tab=v.mapping(aa,bb,sorted(ranges),w,o)
        assert joint==set(a.index)&set(w.index)&set(tab.index)&ranges
        fields=["adult_mass_g",*v.COARSE,"foraging_stratum"]
        o["taxon_gaps"]={}
        for sp in MAP.values():
            ph=aa.phylacine_binomial.map(b.norm);iu=aa.iucn2020_binomial.map(b.norm)
            hits=aa.index[(ph==sp)|(iu==sp)]
            vals=[]
            for i in hits:
                vals.append({"phylacine_key":aa.loc[i,"phylacine_binomial"],"iucn_key":aa.loc[i,"iucn2020_binomial"],"reported":{k:aa.loc[i,k] for k in fields},"source":{k:bb.loc[i,k] for k in fields}})
            o["taxon_gaps"][sp]={"physical":sp in w.index,"acoustic":sp in a.index,"strategy_admitted":sp in tab.index,"range":sp in ranges,"joint":sp in joint,"COMBINE_exact_phylacine_count":int((ph==sp).sum()),"COMBINE_iucn_or_phylacine_rows":vals}
        o["status"]="ORIGINAL_GAPS_VERIFIED";save(o)
        tables=direct_tables(o)
        o["definitions"]=tables["Trait_description"].loc[tables["Trait_description"].Name.isin(["AspectRatioIndex","WingLoadingIndex","BodyMass","CallPeakFrequency","CallDuration"])].to_dict("records")
        o["regional_proxy"]={}
        for sp in MAP.values():
            T={k:d.loc[d.verbatimScientificName.map(b.norm)==sp].copy() for k,d in tables.items() if "verbatimScientificName" in d and "verbatimTraitName" in d}
            m=T["morphology"];c=T["acoustic_signature"]
            ari=numeric(m,"AspectRatioIndex","NA");wli=numeric(m,"WingLoadingIndex","g/dm2")
            mass=numeric(m,"BodyMass","g");mass=mass.loc[mass.verbatimTraitMethod.str.strip().str.casefold().eq("capture")&mass.verbatimTraitValueType.str.casefold().isin(["mean","median","mean of means"])]
            free=c.loc[c.verbatimTraitMethod.str.strip().str.casefold().eq("free-flight")&c.verbatimTraitValueType.str.casefold().isin(["mean","median"])&c.ShortReference.str.strip().ne("")]
            peak=numeric(free,"CallPeakFrequency","kHz");dur=numeric(free,"CallDuration","ms")
            f=["verbatimTraitName","verbatimTraitValue","verbatimTraitUnit","verbatimTraitMethod","verbatimTraitValueType","ShortReference","AdditionalInfo1","AdditionalInfo2"]
            o["regional_proxy"][sp]={"ARI_rows":record(ari,f),"WLI_rows":record(wli,f),"capture_mass_values":mass.verbatimTraitValue.tolist(),"free_flight_peak_values":peak.verbatimTraitValue.tolist(),"free_flight_duration_values":dur.verbatimTraitValue.tolist(),"free_flight_peak_refs":peak.ShortReference.tolist(),"free_flight_duration_refs":dur.ShortReference.tolist(),
                  "diet_trait_names":sorted(T["diet"].verbatimTraitName.unique()),"foraging_trait_names":sorted(T["foraging_habitat"].verbatimTraitName.unique()),
                  "complete_proxy_morphology_sound_mass":bool(len(ari) and len(wli) and len(mass) and len(peak) and len(dur))}
        o["status"]="COMPLETE_SOURCE_AUDIT";save(o)
        print("V43_SUMMARY",json.dumps({"gaps":o["taxon_gaps"],"proxy_support":{k:x["complete_proxy_morphology_sound_mass"] for k,x in o["regional_proxy"].items()}},default=q.numpy_scalar),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:200]
        save(o);raise
if __name__=="__main__":main()
