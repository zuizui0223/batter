"""Replay the European trait file against the two pinned input tables, without fitting outcomes."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile


ROOT = Path(__file__).resolve().parent
SOURCES = {
    "physical": ("physical.zip", "3866df0cc71e1e5556162d26f9a757b7f31b0edddc339c1105ba7bd47e197408", "physical_wing_traits_original.csv", "d3ebe7656a60b44933f4da1a8302ca800bed07e0864d557698bf322eb7b85f49", 45575708211),
    "crosswalk": ("crosswalk.zip", "7ed2df73b812f51f6376590136c79fb5acf42b41395e4e3f68830fb66120b490", "physical_trait_crosswalk.csv", "43bb5284308a9fe732beda51886172cb87268e5d00620eb27956d5808dae809f", 45575962660),
    "audit": ("cold.zip", "422c36c41111f00aebcd92ec0ebd86d87109172a45d8136df8e5ef30f87a6688", "trait_source_audit.csv", "f765e58631a966b9e3b9cfae66a5798b5dd3829d30c6ffec7d785b2c2d9d4289", 45594105716),
}


def rows_from_archive(name):
    archive, zip_digest, member, table_digest, _ = SOURCES[name]
    path = ROOT / "source" / archive
    assert hashlib.sha256(path.read_bytes()).hexdigest() == zip_digest
    with zipfile.ZipFile(path) as z:
        table = z.read(member)
    assert hashlib.sha256(table).hexdigest() == table_digest
    if name == "audit":
        (ROOT / "traits.csv").write_bytes(table)
    return list(csv.DictReader(io.StringIO(table.decode("utf-8-sig"))))


def main():
    raw = {r["Latin names"].strip():r for r in rows_from_archive("physical")}
    cross = {r["species_key"]:r for r in rows_from_archive("crosswalk")}
    traits = rows_from_archive("audit")
    names = [r["species"] for r in traits]
    assert len(set(names)) == len(traits) == 14
    for t in traits:
        src = raw[t["species"]]
        c = cross[t["species_key"]]
        assert c["source_name"] == c["matched_name"] == t["species"]
        assert c["match_type"] == "EXACT" and c["taxonomic_status"] == "ACCEPTED"
        for field, column in [("AR","Aspect ratio"),("WL","Wingloading"),("body_mass","Adult body mass"),("frequency_min","Echolocation frequency minimum"),("frequency_max","Echolocation frequency maximum"),("mean_call_duration","Duration call average")]:
            assert float(t[field]) == float(src[column]) > 0
        assert math.isclose(float(t["frequency_geometric_midpoint"]),math.sqrt(float(t["frequency_min"])*float(t["frequency_max"])))
    provenance = {
        "roster":names, "exact_name_matches":len(traits),
        "original_trait_source":"Haarsma & Siepel, Zenodo, 10.5281/zenodo.7226367",
        "roost_only":"EuroBaTrait 10.6084/m9.figshare.21777161.v2 (additional descriptive column from prior audit)",
        "sources":{k:{"archive_sha256":v[1],"member":v[2],"member_sha256":v[3],"run_id":v[4]} for k,v in SOURCES.items()},
        "fields":{"AR":"dimensionless reported wing aspect ratio","WL":"reported wing loading N/m2","body_mass":"adult mass g","frequency_min":"compiled reported minimum kHz","frequency_max":"compiled reported maximum kHz","frequency_geometric_midpoint":"sqrt(minimum * maximum) kHz","mean_call_duration":"compiled reported mean call duration ms"},
        "previous_model_inputs":["AR","ln(WL)","ln(body_mass)","ln(frequency_geometric_midpoint)","ln(mean_call_duration)"],
        "notes":["Compiled measurements; no missing data imputed; GBIF species keys from pinned exact-name crosswalk. Frequency midpoint is distinct from frequency of maximum energy."],
    }
    (ROOT/"trait_provenance.json").write_text(json.dumps(provenance,indent=2)+"\n")


if __name__ == "__main__":
    main()
