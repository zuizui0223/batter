"""B64C: source-only census of the public Guerra/Fricke interaction compilation.

No ecological score, regression, permutation, height inference, or source-independence
claim is computed.  Original B58P 10-bat/10-reference/20-paired-row/5-genus gates
and the 8-L2 macro gate remain unchanged.  This inventory is not effect support.

Usage:
  python stage_b64c_external_network_census.py INPUT_DIR OUTPUT_DIR
  python stage_b64c_external_network_census.py --acquire INPUT_DIR

INPUT_DIR contains b54.zip, b58f.zip, b59b.zip, neobat.zip and the three exact
Europe PMC workbook members named in WORKBOOKS.  --acquire is a separate, ordinary
public-download mode; it does not run the census or obtain the four input archives.

Novelty criteria were recorded before S1 intersections: a different compilation
citation does not establish independent observations. Exact/clear original study,
site or campaign overlap excludes independence; unresolved provenance is unknown.
The limited author/year matching below generates audit candidates only. It cannot
certify either overlap or novelty. All 62 focal study identities remain unadmitted.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import unicodedata
from urllib.request import Request, urlopen
import zipfile

import numpy as np
import pandas as pd


ARCHIVES = {
    "b54.zip": "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "b59b.zip": "dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90",
    "neobat.zip": "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
}
WORKBOOKS = {
    "ELE-28-0-s001.xlsx": {
        "sha256": "b3af55811f77e43e3c40fd79daa534733cced4c269c86de840fca34d03dbf6b1",
        "sheet": "Network_Plant_Frugivore_Complet", "source": "Guerra2025 Dataset S1",
    },
    "ELE-28-0-s005.xlsx": {
        "sha256": "2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e",
        "sheet": "Fruit_and_seed_traits", "source": "Guerra2025 Dataset S2",
    },
    "ELE-28-0-s003.xlsx": {
        "sha256": "20865ca4cd93f9535d9861571562fd66be96d12860b84cb020c978f4edf6becc",
        "sheet": "Frugivore_traits", "source": "Guerra2025 Dataset S3",
    },
}
SUPPLEMENT_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12696349/supplementaryFiles"
FULLTEXT_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12696349/fullTextXML"
RANGE_MEMBER_SHA = "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"
FRICKE_CATALOG = {
    "doi": "10.5061/dryad.44j0zpcbx",
    "metadata_url": "https://datadryad.org/api/v2/versions/76649/files",
    "filename": "metanetwork_data_and_code.zip", "size": 13162238,
    "digest_type": "sha-256",
    "digest": "9104befc86f96058e88b74f0a204d8a6055197c95b97079a87dc29beea400033",
    "advertised_api_download": "https://datadryad.org/api/v2/files/387011/download",
    "landing_download": "https://datadryad.org/downloads/file_stream/387011",
}


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def norm(value):
    return " ".join(str(value).replace("_", " ").casefold().split())


def citation_key(value):
    value = unicodedata.normalize("NFKD", str(value).casefold()).encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9 ]", "", value).strip()


def joined(values):
    return "|".join(sorted(set(str(v) for v in values)))


def json_text(value):
    return json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False,
                      default=lambda v: v.item() if isinstance(v, np.generic) else str(v))


def member(z, suffix):
    names = [name for name in z.namelist() if name.endswith(suffix)]
    require(len(names) == 1, "unique archive member: " + suffix)
    return z.read(names[0])


def csv(z, suffix, **kwargs):
    return pd.read_csv(io.BytesIO(member(z, suffix)), dtype=str, keep_default_na=False, **kwargs)


def acquire(root):
    """One ordinary official request; stop on HTTP or hash errors, no alternate auth."""
    root.mkdir(parents=True, exist_ok=True)
    cap = 32 * 1024 * 1024
    with urlopen(Request(SUPPLEMENT_URL, headers={"User-Agent": "batter-source-audit/1.0"}),
                 timeout=45) as response:
        data = response.read(cap + 1)
    require(len(data) <= cap, "public supplement exceeds 32 MiB cap")
    z = zipfile.ZipFile(io.BytesIO(data))
    require(z.testzip() is None, "public supplement CRC")
    # Container bytes can vary by retrieval; immutable workbook bytes are the pins.
    values = {name: member(z, name) for name in WORKBOOKS}
    for name, value in values.items():
        require(sha(value) == WORKBOOKS[name]["sha256"], name + " published member hash")
    (root / "guerra2025_official_supplement.zip").write_bytes(data)
    for name, value in values.items():
        (root / name).write_bytes(value)
    receipt = {"mode": "public_source_acquisition_only", "effect_scoring": False,
               "url": SUPPLEMENT_URL, "related_fulltext_url": FULLTEXT_URL,
               "container_sha256": sha(data), "container_bytes": len(data),
               "workbook_pins": WORKBOOKS}
    (root / "guerra2025_acquisition_receipt.json").write_text(json_text(receipt), encoding="utf-8")
    print("B64C_ACQUIRE", json.dumps(receipt, ensure_ascii=False), flush=True)


def possible_reference_match(study, reference):
    """Prespecified broad audit candidate, NOT a resolved bibliographic identity."""
    years = re.findall(r"\b(?:19|20)\d{2}\b", study)
    author_tokens = citation_key(study).split()
    reference_tokens = citation_key(reference).split()
    if not years or not author_tokens or not reference_tokens:
        return False
    author = author_tokens[0]
    return years[-1] in citation_key(reference) and (
        author == reference_tokens[0] or len(author) >= 4 and author in reference_tokens[:5]
    )


def run(root, out, workbook_root=None):
    out.mkdir(parents=True, exist_ok=True)
    workbook_root = root if workbook_root is None else workbook_root
    zips = {}
    for name, digest in ARCHIVES.items():
        data = (root / name).read_bytes()
        require(sha(data) == digest, name + " input hash")
        zips[name] = zipfile.ZipFile(io.BytesIO(data))
        require(zips[name].testzip() is None, name + " CRC")
    sheets, schema = {}, {}
    for name, spec in WORKBOOKS.items():
        data = (workbook_root / name).read_bytes()
        require(sha(data) == spec["sha256"], name + " input hash")
        # Exact string import retains NA labels and original names/IDs/coordinates.
        table = pd.read_excel(io.BytesIO(data), sheet_name=spec["sheet"],
                              dtype=str, keep_default_na=False)
        sheets[name] = table
        schema[name] = {"sheet": spec["sheet"], "rows": len(table), "columns": list(table.columns)}
    interactions = sheets["ELE-28-0-s001.xlsx"].copy()
    plant_traits = sheets["ELE-28-0-s005.xlsx"]
    animals = sheets["ELE-28-0-s003.xlsx"].copy()
    require(len(interactions) == 16090 and len(plant_traits) == 2406 and len(animals) == 1226,
            "published workbook row census")
    require(animals["animal.accepted.species"].is_unique, "unique S3 accepted animal names")
    require(set(interactions["animal.accepted.species"]) == set(animals["animal.accepted.species"]),
            "S1/S3 animal identity agreement")
    require(interactions["net.id"].nunique() == 251 and interactions["study.id"].nunique() == 162
            and len(interactions[["latitude", "longitude"]].drop_duplicates()) == 181,
            "source network/study/coordinate census")
    require(interactions["WCVP_plant_species_name"].nunique() == 2406, "source plant census")

    raw_range = member(zips["b54.zip"], "all_bat_range_cache.npz")
    require(sha(raw_range) == RANGE_MEMBER_SHA, "original range member hash")
    with np.load(io.BytesIO(raw_range), allow_pickle=False) as data:
        roster = {norm(n): str(f) for n, f in zip(data["names"], data["family"])}
    require(len(roster) == 1141, "fixed 1141-bat roster")
    interactions["bat"] = interactions["animal.accepted.species"].map(norm)
    interactions["source_excel_row"] = np.arange(2, len(interactions) + 2)
    bats = interactions[interactions.bat.isin(roster)].copy()
    bats["range_family"] = bats.bat.map(roster)
    require(len(bats) == 1917 and bats.bat.nunique() == 92 and bats["net.id"].nunique() == 100
            and bats["study.id"].nunique() == 62
            and len(bats[["latitude", "longitude"]].drop_duplicates()) == 74,
            "frozen exact-bat source census")
    require(bats.bat.str.split().str[0].nunique() == 43, "exact-bat genus census")
    bats.to_csv(out / "s1_exact_phylacine_bat_links.csv", index=False)

    # Genus recognition is only a list of unresolved mapping candidates.
    # None of these 14 names is mapped, added to a trait roster, or scored.
    animals["bat"] = animals["animal.accepted.species"].map(norm)
    bat_genera = {name.split()[0] for name in roster}
    candidates = animals[animals["animal.class"].eq("Mammalia") & ~animals.bat.isin(roster)
                         & animals.bat.str.split().str[0].isin(bat_genera)]
    require(len(candidates) == 14, "unmapped bat-genus candidate census")
    candidates[["animal.accepted.species", "All_Network_Names"]].to_csv(
        out / "bat_genus_candidates_not_exactly_mapped.csv", index=False)
    interactions[interactions.bat.isin(candidates.bat)].to_csv(
        out / "s1_unmatched_bat_candidate_links.csv", index=False)

    network = bats.groupby(["study.id", "net.id"], dropna=False).agg(
        rows=("bat", "size"), bats=("bat", "nunique"), plants=("WCVP_plant_species_name", "nunique"),
        country=("country ", "first"), locality=("locality", "first"),
        latitude=("latitude", "first"), longitude=("longitude", "first"), year=("year", "first"),
    ).reset_index()
    # The row table retains any within-ID metadata variation; do not silently call
    # these coordinates independent sites or transform this inventory into folds.
    network.to_csv(out / "s1_exact_bat_network_census.csv", index=False)

    neo = zips["neobat.zip"]
    refs = csv(neo, "NeoBat_Interactions_References.csv", encoding="latin-1")
    raw = csv(neo, "NeoBat_Interactions_Records.csv", encoding="latin-1")
    old = csv(zips["b59b.zip"], "all_reference_region_rows.csv")
    nw_ledger = csv(zips["b58f.zip"], "resource_source_ledger.csv")
    old_ledger = csv(zips["b59b.zip"], "fruit_resource_ledger.csv")
    require(len(raw) == 2571 and len(refs) == 169 and refs.RefCode.is_unique,
            "NeoBat reference/record census")
    require(len(nw_ledger) == 1840 and len(old_ledger) == 1993 and len(old) == 3843,
            "original source ledger census")
    require(set(raw.RefCode) <= set(refs.RefCode), "NeoBat reference keys")
    old_refs = old.reference.drop_duplicates()
    require(len(old_refs) == 311, "Aziz original reference census")
    nw_rows, old_rows = [], []
    for study, q in network.groupby("study.id"):
        for ref in refs.itertuples():
            if possible_reference_match(study, ref.Reference):
                nw_rows.append({"study_id": study, "candidate_neobat_ref": ref.RefCode,
                                "candidate_reference": ref.Reference,
                                "source_localities": joined(q.locality),
                                "status": "CANDIDATE_BIBLIOGRAPHIC_OVERLAP_REQUIRES_MANUAL_SOURCE_CHECK"})
        for reference in old_refs:
            if possible_reference_match(study, reference):
                old_rows.append({"study_id": study, "candidate_aziz_reference": reference,
                                 "status": "CANDIDATE_BIBLIOGRAPHIC_OVERLAP_REQUIRES_MANUAL_SOURCE_CHECK"})
    nw_candidates = pd.DataFrame(nw_rows, columns=["study_id", "candidate_neobat_ref",
        "candidate_reference", "source_localities", "status"])
    old_candidates = pd.DataFrame(old_rows, columns=["study_id", "candidate_aziz_reference", "status"])
    require(nw_candidates.study_id.nunique() == 10 and old_candidates.study_id.nunique() == 4,
            "frozen candidate-reference census")
    nw_candidates.to_csv(out / "reference_overlap_candidates.csv", index=False)
    old_candidates.to_csv(out / "reference_overlap_candidates_aziz.csv", index=False)

    provenance = []
    for study, q in bats.groupby("study.id"):
        n = nw_candidates[nw_candidates.study_id.eq(study)]
        o = old_candidates[old_candidates.study_id.eq(study)]
        candidate = bool(len(n) + len(o))
        provenance.append({
            "study_id": study, "raw_link_rows": len(q), "exact_mapped_bats": q.bat.nunique(),
            "original_networks": q["net.id"].nunique(),
            "unique_coordinates": len(q[["latitude", "longitude"]].drop_duplicates()),
            "countries": joined(q["country "]),
            "neobat_candidate_refcodes": joined(n.candidate_neobat_ref),
            "aziz_candidate_reference": joined(o.candidate_aziz_reference),
            "independence_status": "POSSIBLE_OVERLAP_NOT_ADMITTED" if candidate
                else "UNRESOLVED_PROVENANCE_NOT_ADMITTED",
            "new_independent_source_admitted": False,
        })
    provenance = pd.DataFrame(provenance)
    require(len(provenance) == 62 and not provenance.new_independent_source_admitted.any(),
            "all studies retained without independence claims")
    require(provenance.independence_status.eq("POSSIBLE_OVERLAP_NOT_ADMITTED").sum() == 14
            and provenance.independence_status.eq("UNRESOLVED_PROVENANCE_NOT_ADMITTED").sum() == 48,
            "candidate/unknown status closure")
    provenance.to_csv(out / "all_study_provenance_status.csv", index=False)
    result = {
        "stage": "B64C", "status": "SOURCE_CENSUS_COMPLETE_INDEPENDENCE_UNRESOLVED",
        "effect_scoring": False, "source_archive_pins": ARCHIVES, "workbook_pins": WORKBOOKS,
        "schema": schema,
        "source_all": {"links": 16090, "animal_species": 1226, "plant_species": 2406,
                       "original_networks": 251, "study_ids": 162, "coordinates": 181},
        "exact_bat_rows": len(bats), "exact_bat_species": bats.bat.nunique(),
        "genera": bats.bat.str.split().str[0].nunique(),
        "family_link_counts": bats.range_family.value_counts().to_dict(),
        "networks": bats["net.id"].nunique(), "studyids": bats["study.id"].nunique(),
        "coordinates": len(bats[["latitude", "longitude"]].drop_duplicates()),
        "countries": sorted(bats["country "].unique()),
        "unmapped_bat_genus_candidates": candidates["animal.accepted.species"].tolist(),
        "unmatched_candidate_link_rows": int(interactions.bat.isin(candidates.bat).sum()),
        "possible_overlap_neobat_studies": 10, "possible_overlap_aziz_studies": 4,
        "possible_overlap_any_studies": 14, "unresolved_without_candidate_studies": 48,
        "source_independence_admitted_studies": 0,
        "height_status": "S1 has no actual organ height, feeding height, crop amount or observation effort field.",
        "trait_axis_warning": "S1 Dispersal_unit_smaller_Axis is not fruit width and is not used. "
            "S2 row-level genus-inference flags require axis-specific Notes; no trait values are scored here.",
        "provenance_warning": "Author-year candidates are not resolved original studies. Unmatched studies "
            "are UNKNOWN, not novel. Coordinates and repeated networks are not independent replicates.",
        "interpretation": "Positive compiled links only; no unrecorded link is an ecological zero. "
            "No food preference, abundance, actual substitution, loss risk, or vertical access is inferred.",
        "gates": "Original B58P 10-bat/10-reference/20-paired-row/5-genus and plant-coverage gates, "
            "plus 8-L2 macro gate, unchanged. This census is not eligible effect support.",
        "original_fricke_catalog_pin": FRICKE_CATALOG,
        "output_sha256": {path.name: sha(path.read_bytes()) for path in sorted(out.glob("*.csv"))},
    }
    (out / "result.json").write_text(json_text(result), encoding="utf-8")
    print("B64C_RESULT", json.dumps(result, ensure_ascii=False, allow_nan=False,
          default=lambda v: v.item() if isinstance(v, np.generic) else str(v)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?")
    parser.add_argument("out", type=Path, nargs="?")
    parser.add_argument("--acquire", type=Path, metavar="INPUT_DIR")
    parser.add_argument("--workbooks", type=Path, help="optional separate directory for pinned S1/S2/S3")
    args = parser.parse_args()
    if args.acquire is not None:
        require(args.root is None and args.out is None and args.workbooks is None,
                "acquisition and census are separate modes")
        acquire(args.acquire)
    else:
        require(args.root is not None and args.out is not None, "INPUT_DIR and OUTPUT_DIR required")
        run(args.root, args.out, args.workbooks)
