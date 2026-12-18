"""Rebuild the four v6 tables that are already present in other forms in batter."""
import base64
import hashlib
import io
from pathlib import Path
import sqlite3
import zipfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ARCHIVE = ROOT / "prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64"
DIGITS = ROOT / ("prospective/macro_community_fd/wing_call_transfer/"
                 "functional_layer_manuscript/all_pair_layer_transfer/"
                 "wing_convergence/castillo2020_table1_means.csv")


def csv_bytes(frame):
    return frame.to_csv(index=False, float_format="%.15g", lineterminator="\n").encode()


def recover():
    payload = base64.b64decode(ARCHIVE.read_bytes())
    if hashlib.sha256(payload).hexdigest() != "41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2":
        raise ValueError("The frozen v13 archive has changed.")
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        decisions = archive.read("pair_decisions_v09.csv")
        db = sqlite3.connect(":memory:")
        try:
            db.deserialize(archive.read("BatVerticalDB_v0.9_design.sqlite"))
            locations = pd.read_sql_query(
                "SELECT * FROM forest_coordinate_candidates WHERE "
                "(source='forest' AND landscape_id NOT IN ('Catuaba','Pinkaiti')) OR "
                "(source='recovery' AND landscape_id='Guaribas_SEMA3') OR "
                "(source='intake' AND landscape_id='MorroSaoPedro') ORDER BY landscape_id", db)
        finally:
            db.close()

    raw = pd.read_csv(io.BytesIO(decisions))
    cap = raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 "
                    "and effort_ratio_consistent==1 and effort_ratio>0 "
                    "and absolute_effort_ratio_conflict==0 and count_total>=5").copy()
    cap["design_ratio"] = np.log(cap.LD3 / cap.LD5)
    cap["use"] = ~cap.landscape_id.isin(
        ["Pinkaiti", "Catuaba", "Tolima", "PedrasGrandes", "Makiling", "Palanan"])
    cap = cap.rename(columns={"landscape_id": "forest", "taxon_key": "sp", "panel_id": "panel",
                              "lower_count": "L", "upper_count": "U", "effort_ratio": "r",
                              "plant_diet_fraction": "plant", "det_fruit": "fruit"})
    cap = cap["forest panel sp genus U L r use plant fruit design_ratio digit_unflagged source_url".split()]
    digits = pd.read_csv(DIGITS).rename(columns={"species": "sp", "flag": "source_flag"})
    digits = digits.loc[digits.sp.isin(raw.taxon_key), "sp source_flag FL LD3 LD4 LD5 n".split()].sort_values("sp")
    return {"pair_decisions_v09.csv": decisions, "capture.csv": csv_bytes(cap),
            "digits.csv": csv_bytes(digits), "locations_archive.csv": locations.to_csv(index=False, lineterminator="\n").encode()}


def main():
    expected = {p: h for h, p in (line.split() for line in (HERE / "inputs.sha256").read_text().splitlines())}
    tables = recover()
    for filename, data in tables.items():
        path = HERE / "data" / filename
        if hashlib.sha256(data).hexdigest() != expected[f"data/{filename}"]:
            raise ValueError(f"Reconstruction failed for {filename}. Check inputs and package versions.")
        if path.exists() and path.read_bytes() != data:
            raise FileExistsError(f"Refusing to overwrite a modified file at {path}")
    for filename, data in tables.items():
        path = HERE / "data" / filename
        if not path.exists():
            path.write_bytes(data)


if __name__ == "__main__":
    main()
