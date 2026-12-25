"""Build species inputs and external endpoints. No heights enter the trait extraction."""
from argparse import ArgumentParser
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import sys
from zipfile import ZipFile

from docx import Document
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "resource_climate_layers"
sys.path.insert(0, str(DATA))
from prepare import traits as original_traits


def hearing(work):
    source = work / "functional_layer_sources"
    assert sha256((source/"hearing.doc").read_bytes()).hexdigest() == "a6a5e45e95b4f2e688c91a39c8c08575f5449e8f3eff550b9b551d49ab5e1f66"
    tab = Document(source/"hearing.docx").tables[1]
    assert len(tab.rows)==140 and "Basilar membrane" in tab.rows[0].cells[2].text
    records = []
    # Table S2, rows 1-86 are Chiroptera (row 87 separates the other orders).
    for i,row in enumerate(tab.rows[1:87],1):
        cs = [" ".join(x.text.split()) for x in row.cells]
        name = cs[1].lower().replace(" ","_")
        # Exclude genus-only records, subspecies, morphs, and uncertain identifications.
        if not re.fullmatch("[a-z]+_[a-z]+",name):
            continue
        bm = re.match(r"^([0-9.]+)(?:\s|$)",cs[2])
        # No midpoint assigned to ranges or multiple reported cochlear turn counts.
        turns = float(cs[4]) if re.fullmatch(r"\d+(?:\.\d+)?",cs[4]) else np.nan
        records.append(dict(species=name,supplement_row=i,basilar_mm=float(bm[1]) if bm else np.nan,
                            cochlear_turns=turns,basilar_source=cs[3],turn_source=cs[5]))
    return pd.DataFrame(records).set_index("species",verify_integrity=True)


def main(work):
    field = pd.read_csv(DATA/"field.csv")[["method","forest","species","low","high","effort_ratio"]]
    external = pd.read_csv(HERE.parent/"integrated_layer_transfer/external.csv").query("exact")
    paired = pd.read_csv(HERE.parent/"foraging_transfer/lagged_activity/recording_checked/paired_windows.csv.gz")
    acoustic = paired[paired.landscape.isin(["Greensboro","Nouragues"])].copy()
    assert not acoustic.duplicated(["landscape","station","date","hour","species"]).any()
    acoustic = acoustic.groupby(["landscape","species"],as_index=False)[["low","high","buzz_low","buzz_high"]].sum(min_count=1)
    acoustic = acoustic.rename(columns={"landscape":"forest"}).assign(method="acoustic",effort_ratio=1.)
    parts = [field.assign(source="core"),external[field.columns].assign(source="external"),
             acoustic.assign(source="external")]
    joined = pd.concat(parts,ignore_index=True)
    assert not joined.duplicated(["method","forest","species"]).any()
    assert joined[["low","high"]].ge(0).all().all() and joined.effort_ratio.gt(0).all()
    targets = sorted(set(joined.species)|{"plecotus_auritus","rhinolophus_ferrumequinum"})
    t = original_traits(work,targets)
    combine = work/"combine_reported_v4.csv"
    assert sha256(combine.read_bytes()).hexdigest()=="14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92"
    c = pd.read_csv(combine).query("order=='Chiroptera'")
    c.index=c.iucn2020_binomial.str.lower().str.replace(" ","_")
    t=t.join(c[["det_diet_breadth_n"]])
    ear = hearing(work)
    hits = ear.loc[ear.index.intersection(t.index)]
    hits.rename_axis("species").to_csv(HERE/"hearing_sources.csv",float_format="%.10g")
    t=t.join(hits[["basilar_mm","cochlear_turns"]])
    with ZipFile(work/"phylacine_release.zip") as archive:
        raw=archive.read("Data/Traits/Trait_data.csv")
    assert sha256(raw).hexdigest()=="fa302ddd0daa887890299206cbc2f9ba1634fd0eca744d4e16a20dcefc4fbd22"
    mass=pd.read_csv(BytesIO(raw),encoding="latin1")
    mass.index=mass["Binomial.1.2"].str.lower().replace({"pipistrellus_subflavus":"perimyotis_subflavus"})
    audit=t[["adult_mass_g"]].join(mass[["Mass.g","Mass.Method"]])
    audit["ratio"]=np.exp(abs(np.log(audit.adult_mass_g/audit["Mass.g"])))
    audit["flag"]=audit.ratio.ge(2)
    audit["analysis_mass_g"]=audit.adult_mass_g.mask(audit.flag)
    # PHYLACINE and the Tapajos checklist both give 5.4 g, consistent with adult museum mass.
    focal="peropteryx_macrotis"
    assert audit.loc[focal,"Mass.g"]==5.4 and audit.loc[focal,"flag"]
    audit.loc[focal,"analysis_mass_g"]=5.4
    audit.rename_axis("species").to_csv(HERE/"mass_audit.csv",float_format="%.10g")
    t=t.join(audit[["analysis_mass_g","flag"]])
    local = pd.read_csv(HERE.parent/"multicontinent_strata_profiles/regional_aspect.csv").set_index("species")
    t["regional_AR"]=local.AR.reindex(t.index).combine_first(t.AR)
    t.rename_axis("species").to_csv(HERE/"traits.csv",float_format="%.10g")
    joined.to_csv(HERE/"field.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("work",type=Path)
    main(ap.parse_args().work)
