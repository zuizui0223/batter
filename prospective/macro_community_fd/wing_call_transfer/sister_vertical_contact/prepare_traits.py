"""Recover harmonically comparable call features and measured wing shape from published tables."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re

import pandas as pd
import pymupdf

HERE = Path(__file__).resolve().parent
WING_SHA = "7f4c35c71567870cd75ce883fa8c8b1e45339761ae692fad0e1d8cdbbcc440f2"
CALL_SHA = "cae0045e5087c47964c0d02f7396f3525560b74088621fd121261e6b496bf9f0"


def wing_table(path):
    assert sha256(path.read_bytes()).hexdigest() == WING_SHA
    pattern = re.compile(r"^\s*([A-Z][a-z]+ [a-z]+)\s*(\*)?\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+")
    with pymupdf.open(path) as source:
        rows = [match.groups() for i in (140, 141) for line in source[i].get_text(sort=True).splitlines()
                if (match := pattern.match(line))]
    frame = pd.DataFrame(rows, columns=["species", "estimated", "mass_g", "aspect_ratio", "relative_loading"])
    assert len(frame) == 48 and frame.estimated.notna().sum() == 7
    frame["species"] = frame.species.str.lower().str.replace(" ", "_")
    return frame.loc[frame.estimated.isna()].drop(columns="estimated")


def third_harmonic(path):
    assert sha256(path.read_bytes()).hexdigest() == CALL_SHA
    # Preserve table order. Short grouped labels and the two-species labels must not be
    # carried over as records of the preceding unambiguous species.
    heading = re.compile(r"([A-Z][a-z]+) ([a-z]+)(?:[/ (]|$)")
    summary = r"([\d.]+)\s*±\s*[\d.]+\s*\([^)]*\)"
    row = re.compile(r"^3\s+" + summary + r"\s+([\d.]+)\s+([\d.]+)\s+" +
                     summary + r"\s+" + summary + r"\s+" + summary + r"\s+(-|\d+)\s+(\d+)")
    values = []
    with pymupdf.open(path) as doc:
        for page in (3, 4, 5):
            species = None
            lines = doc[page].get_text().splitlines()
            for i, line in enumerate(lines):
                if line.startswith("The predominant diet"):
                    break
                label = heading.search(line)
                if label and ("(" in line or "/" in line):
                    if "micronycteris microtis" in line.lower() or "/" in line:
                        species = None
                    else:
                        species = "_".join(s.lower() for s in label.groups())
                if line != "3" or species is None:
                    continue
                match = row.match(" ".join(lines[i:i+14]))
                if not match:
                    continue
                peak, max_khz, min_khz, start, end, duration, _, pulses = match.groups()
                values.append(dict(species=species, peak_khz=float(peak), duration_ms=float(duration),
                                   sweep_khz=round(float(start)-float(end), 8),
                                   table_span_khz=round(float(max_khz)-float(min_khz), 8),
                                   pulses=int(pulses)))
    out = pd.DataFrame(values)
    assert len(out) == 24 and out.species.is_unique and (out.sweep_khz > 0).all()
    focal = out.set_index("species")
    assert focal.loc["phyllostomus_elongatus", "peak_khz"] == 61
    assert focal.loc["phyllostomus_hastatus", "peak_khz"] == 47
    return out


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("wing_pdf", type=Path)
    parser.add_argument("call_pdf", type=Path)
    args = parser.parse_args()
    wing = wing_table(args.wing_pdf)
    voice = third_harmonic(args.call_pdf)
    wing[["species", "mass_g", "aspect_ratio"]].sort_values("species").to_csv(
        HERE / "regional_wings.csv", index=False, lineterminator="\n")
    features = wing.merge(voice, on="species", how="inner", validate="one_to_one").sort_values("species")
    features.to_csv(HERE / "measured_traits.csv", index=False, lineterminator="\n")
    print(f"Measured wing {len(wing)}, parsed HME3 calls {len(voice)}, exact complete join {len(features)}")
    print(features.species.tolist())
