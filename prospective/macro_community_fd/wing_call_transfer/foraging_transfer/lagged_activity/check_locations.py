"""Sensitivity using only annotations with a unique archive location and recorded paired hours."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import pandas as pd

from analyze import main as evaluate
from prepare import FG, HERE
from tempfile import TemporaryDirectory


def matched(panel, raw, check_labels=True, check_hours=True):
    labels = pd.read_csv(HERE / "file_positions.csv.gz")
    raw = raw.merge(labels, left_on=["IN.FILE", "Position_color"], right_on=["file", "position"],
                    how="left", validate="many_to_one")
    assert raw.unique_match.notna().all()
    keep = raw.MANUAL_ID.str.lower().isin(FG)
    if check_labels:
        keep &= raw.unique_match
    raw = raw[keep].copy()
    raw["species"] = raw.MANUAL_ID.str.lower().map(FG)
    raw["time"] = pd.to_datetime(raw.DATE + " " + raw.TIME, format="%d/%m/%Y %H:%M:%S").dt.floor("h")
    raw[["layer", "station"]] = raw.position.str.split(".", regex=False, expand=True)
    raw["buzz"] = raw.buzz.eq("yes")
    keys = ["station","time","species"]
    fields = raw.groupby(keys + ["layer"]).buzz.agg(n="size", buzz="sum").unstack("layer")
    fields.columns = ["_".join(tup) for tup in fields.columns]
    fields = fields.rename(columns={"n_above":"high", "n_below":"low", "buzz_above":"buzz_high", "buzz_below":"buzz_low"})
    hours = pd.read_csv(HERE / "archived_hours.csv", parse_dates=["time"])
    hours[["layer","station"]] = hours.position.str.split(".", regex=False, expand=True)
    paired = hours.pivot(index=["station","time"], columns="layer", values="wav_files").dropna()
    assert paired.gt(0).all().all()
    fg = panel[panel.landscape.eq("Nouragues")].copy()
    offset = fg.hour + 24 * fg.hour.lt(12).astype(int)
    fg["time"] = pd.to_datetime(fg.date) + pd.to_timedelta(offset, unit="h")
    if check_hours:
        fg = fg.merge(paired.reset_index()[["station","time"]], validate="many_to_one")
    stand = fg.set_index(keys)
    clean = fields.reindex(stand.index).fillna(0)
    assert clean.le(stand[clean.columns]).all().all()
    removed = stand[clean.columns] - clean
    audit = dict(published_paired_hours=134, retained_paired_hours=len(fg[["station","time"]].drop_duplicates()),
                 excluded_annotations_at_retained_hours={k:int(v) for k,v in removed.sum().items()})
    stand[clean.columns] = clean
    new = stand.reset_index().drop(columns="time")
    return pd.concat([panel[panel.landscape.ne("Nouragues")], new[panel.columns]]), audit


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("unconsolidated_csv", type=Path)
    args = parser.parse_args()
    assert sha256(args.unconsolidated_csv.read_bytes()).hexdigest() == "2fc73130d23ae4bbc173ce2c7d92bad50a171eb8887b9af64d1f22d88d26a902"
    source, raw = pd.read_csv(HERE / "paired_windows.csv.gz"), pd.read_csv(args.unconsolidated_csv)
    panel, audit = matched(source, raw)
    folder = HERE / "recording_checked"
    folder.mkdir(exist_ok=True)
    panel.to_csv(folder / "paired_windows.csv.gz", index=False, compression={"method":"gzip","mtime":0})
    (folder / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    # Isolate the two changes that can alter the comparison, always refitting on the same protocol.
    comparisons = []
    for labels, hours in [(False,False), (True,False), (False,True), (True,True)]:
        variant, info = matched(source, raw, labels, hours)
        with TemporaryDirectory() as tmp:
            temp = Path(tmp)
            variant[variant.landscape.eq("Nouragues")].to_csv(temp / "paired_windows.csv.gz", index=False)
            evaluate(temp)
            scores = pd.read_csv(temp / "scores.csv")
        comparisons.append(scores.assign(check_labels=labels, check_hours=hours,
                                         paired_hours=info["retained_paired_hours"]))
    pd.concat(comparisons).to_csv(folder / "location_sensitivity.csv", index=False, float_format="%.12g")
