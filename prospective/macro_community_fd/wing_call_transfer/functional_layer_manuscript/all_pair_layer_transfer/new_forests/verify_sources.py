"""Check the two new forest transcriptions. Optionally verify every Mocoa cell against the publisher PDF."""
import argparse
import csv
import hashlib
import re
import unicodedata
from pathlib import Path

HERE = Path(__file__).resolve().parent
MOCOA_PDF_SHA = "44a4fac4608532f01c293dd0f81c1e8fb4a9c43fbfd964b79e4cdb9183ceb5b3"


def table(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def verify_mocoa_pdf(pdf_path, counts):
    import pymupdf

    assert hashlib.sha256(pdf_path.read_bytes()).hexdigest() == MOCOA_PDF_SHA
    found = {}
    with pymupdf.open(pdf_path) as pdf:
        lines = unicodedata.normalize("NFKC", pdf[5].get_text(sort=True)).splitlines()
    for line in lines:
        row = re.search(r"([A-Z][a-z]+(?: cf\.)? [a-z]+)\s+(?:SF|NF|I|N)\s+(\d+)\s+(\d+)\s+(\d+)\s*\(", line)
        if row:
            species, low, high, total = row.groups()
            assert int(low) + int(high) == int(total)
            found[species.lower().replace(".", "").replace(" ", "_")] = int(low), int(high)
    assert found == counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mocoa-pdf", type=Path)
    args = parser.parse_args()
    data = table("captures.csv")
    assert len(data) == len({(r["forest"], r["species"]) for r in data})
    assert all(float(r["effort_ratio"]) == 1 for r in data)
    groups = {forest: {r["species"]: (int(r["low"]), int(r["high"])) for r in data if r["forest"] == forest}
              for forest in ("Mocoa", "Caparu")}
    mocoa = groups["Mocoa"]
    assert len(mocoa) == 20
    assert tuple(map(sum, zip(*mocoa.values()))) == (92, 89)
    assert tuple(sum(n > 0 for n in col) for col in zip(*mocoa.values())) == (15, 13)
    if args.mocoa_pdf:
        verify_mocoa_pdf(args.mocoa_pdf, mocoa)
    caparu = groups["Caparu"]
    for r in table("caparu_table3_checked.csv"):
        pair = tuple(sum(int(r[f"{habitat}_{layer}"]) for habitat in ("colina", "terraza", "igapo"))
                     for layer in ("low", "high"))
        assert sum(pair) == int(r["printed_total"])
        assert pair == caparu[r["species"]]
    assert len(caparu) == len(table("caparu_table3_checked.csv")) == 15
    assert tuple(map(sum, zip(*caparu.values()))) == (28, 52)
    # Source table 6 excludes five unidentified bats; table 1 includes them.
    assert (10 + 1 + 18, 13 + 11 + 32) == (29, 56)
    assert (10 + 2 + 18, 14 + 12 + 34) == (30, 60)
    assert sum(sum(pair) for pair in caparu.values() if sum(pair) >= 5) == 66
    assert sum(1 for pair in caparu.values() if sum(pair) >= 5) == 5
    print("Mocoa and Caparu counts and effort checks passed.")


if __name__ == "__main__":
    main()
