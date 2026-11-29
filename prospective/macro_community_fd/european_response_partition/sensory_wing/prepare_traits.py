"""Rebuild the 14-species acoustic-trait table from the original EuroBaTrait v2 files."""

import argparse
import csv
import hashlib
import io
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import median


SOURCE_DIGESTS = {
    "04_acoustic_signature.csv": "22381fc194772a55190d463278dee95707d7d3ca5e84a60e980c8c7bd18f3604",
    "Taxon.csv": "d2789d8e8775c7693282b45f7832d54475054d9d596cab37464b505e91d9db68",
    "Trait_description.csv": "a990aa682fc9d417181368ed6a23eb24847d79640c573de9e71293bde9c6e2e7",
}
TRAITS = {"CallPeakFrequency": "khz", "CallDuration": "ms"}
MISSING = {"", "na", "n/a", "none", "nan", "unknown", "not known", "not specified"}
HEADER = ["species", "peak_khz", "duration_ms", "peak_reference_count", "duration_reference_count"]


def read_source(directory, name):
    data = (directory / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != SOURCE_DIGESTS[name]:
        raise ValueError(f"SHA-256 does not match the published v2 input: {name}")
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline="")))


def taxon_name(value):
    return re.sub(r"[\s_]+", "_", value.strip().lower())


def summarize_calls(rows, taxa):
    by_reference = defaultdict(list)
    for row in rows:
        trait = row["verbatimTraitName"]
        if trait not in TRAITS or row["verbatimTraitMethod"].strip().casefold() != "free-flight":
            continue
        species = taxon_name(row["verbatimScientificName"])
        if species not in taxa or not re.fullmatch(r"[a-z-]+_[a-z-]+", species):
            continue
        if row["verbatimTraitUnit"].strip().casefold().replace(" ", "") != TRAITS[trait]:
            continue
        if row["verbatimTraitValueType"].strip().casefold() not in {"mean", "average", "median"}:
            continue
        reference = row["FullReference"].strip()
        if reference.casefold() in MISSING:
            reference = row["ShortReference"].strip()
        if reference.casefold() in MISSING:
            continue
        try:
            value = float(row["verbatimTraitValue"])
        except ValueError:
            continue
        if math.isfinite(value) and value > 0:
            by_reference[(species, trait, reference)].append(value)

    # Each reference supplies one summary per species and trait, regardless of its row count.
    by_species = defaultdict(list)
    for (species, trait, _), values in by_reference.items():
        by_species[(species, trait)].append(median(values))
    return {key: (median(values), len(values)) for key, values in by_species.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Directory of the three v2 source CSVs")
    parser.add_argument("--root", type=Path, required=True, help="Archived european_response_partition directory")
    parser.add_argument("--out", type=Path, required=True, help="Destination CSV")
    args = parser.parse_args()

    taxa = {taxon_name(row["verbatimScientificName"]) for row in read_source(args.source, "Taxon.csv")}
    dictionary = {row["Name"]: row["Unit"].strip().casefold()
                  for row in read_source(args.source, "Trait_description.csv")}
    if any(dictionary.get(trait) != unit for trait, unit in TRAITS.items()):
        raise ValueError("Source dictionary has unexpected trait names or units")
    summaries = summarize_calls(read_source(args.source, "04_acoustic_signature.csv"), taxa)

    with (args.root / "traits" / "traits.csv").open(encoding="utf-8-sig", newline="") as stream:
        roster = [row["species"] for row in csv.DictReader(stream)]
    if len(roster) != 14 or len(set(roster)) != 14:
        raise ValueError("Expected the archived 14-species European roster")
    result = []
    for species in roster:
        name = taxon_name(species)
        peak, n_peak = summaries[(name, "CallPeakFrequency")]
        duration, n_duration = summaries[(name, "CallDuration")]
        result.append((species, peak, duration, n_peak, n_duration))

    with args.out.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(result)


if __name__ == "__main__":
    main()
