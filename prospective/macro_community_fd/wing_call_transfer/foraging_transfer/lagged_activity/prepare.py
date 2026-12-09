"""Rebuild the paired recording windows from the three cited public sources."""
import argparse
from hashlib import md5, sha256
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
US = dict(EPTFUS="eptesicus_fuscus", LASBOR="lasiurus_borealis", LASCIN="lasiurus_cinereus",
          LASNOC="lasionycteris_noctivagans", NYCHUM="nycticeius_humeralis",
          PERSUB="perimyotis_subflavus", TADBRA="tadarida_brasiliensis")
FG = dict(corbre="cormura_brevirostris", myorip="myotis_riparius", perkap="peropteryx_kappleri",
          permac="peropteryx_macrotis", sacbil="saccopteryx_bilineata", saclep="saccopteryx_leptura")
BY = dict(Pnat="pipistrellus_nathusii", Ppyg="pipistrellus_pygmaeus", Vmur="vespertilio_murinus",
          Mnat="myotis_nattereri", Mdas="myotis_dasycneme", Bbar="barbastella_barbastellus",
          Mdau="myotis_daubentonii", Ppip="pipistrellus_pipistrellus", Enil="eptesicus_nilssonii",
          Nlei="nyctalus_leisleri", Nnoc="nyctalus_noctula", Eser="eptesicus_serotinus", Malc="myotis_alcathoe")


def read(path, checksum, digest=sha256):
    assert digest(path.read_bytes()).hexdigest() == checksum, path
    return pd.read_csv(path)


def nightly(frame, positions, column, roster, landscape, station, suffix=""):
    cols = [code + suffix for code in roster]
    counts = frame.melt(id_vars=["date", column], value_vars=cols, var_name="code")
    counts["species"] = counts.code.map({code + suffix: name for code, name in roster.items()})
    counts["layer"] = counts[column].map(dict(zip(positions, ["low", "high"])))
    counts = counts.dropna(subset=["layer"]).pivot(index=["date", "species"], columns="layer", values="value")
    assert counts.notna().all().all()
    return counts.reset_index().assign(station=station, landscape=landscape, hour=-1)


def paired_sources(us_path, guiana_dir, belarus_path):
    us = read(us_path, "9587f012036c3f5798dc6e4fcecb70d6", md5)
    us = us[us.site.isin(["woods", "wild", "roof"]) & us.complete.eq("yes") &
            us.date.between("2017-04-01", "2020-12-31") & us.night_span.gt(0)]
    assert not us.duplicated(["site", "date"]).any()
    us = us[us.groupby("date").site.transform("size").eq(3)]
    assert us.date.nunique() == 512 and us.groupby("date").night_span.nunique().eq(1).all()
    yield nightly(us, ["woods", "wild"], "site", US, "Greensboro", "8m_11m", "_raw")

    fg = read(guiana_dir / "Bats.csv", "5e09a20dbc80d9405f522a576d42f85c4b8f0a19d35dda8c50f8a26135b0fa14")
    events = read(guiana_dir / "Bats_Unconsolidated.csv",
                  "2fc73130d23ae4bbc173ce2c7d92bad50a171eb8887b9af64d1f22d88d26a902")
    fg = fg[fg.Bat.isin(FG) & ~fg.HOUR.isin([6, 18])].copy()
    fg["date"] = pd.to_datetime(fg.Date, format="%m/%d/%Y")
    assert fg.date.dt.day.eq(fg.DAY).all()
    keys = ["date", "Tower", "HOUR", "Canopy", "Bat"]
    counts = fg.set_index(keys).Number
    timestamps = pd.to_datetime(events["IN.FILE"].str.extract(r"(\d{8}_\d{6})")[0],
                                format="%Y%m%d_%H%M%S")
    recorded = pd.to_datetime(events.DATE + " " + events.TIME, format="%d/%m/%Y %H:%M:%S")
    assert timestamps.eq(recorded).all() and timestamps.dt.hour.eq(events.HOUR).all()
    assert set(events.buzz) == {"yes", "no"}
    events["date"] = timestamps.dt.normalize() - pd.to_timedelta((events.HOUR < 12).astype(int), unit="D")
    events[["Canopy", "Tower"]] = events.Position_color.str.split(".", regex=False, expand=True)
    events["Bat"] = events.MANUAL_ID.str.lower()
    events = events[events.Bat.isin(FG) & ~events.HOUR.isin([6, 18])].copy()
    events["attempt"] = events.buzz.eq("yes").astype(int)
    by_bin = events.groupby(keys).attempt.agg(["sum", "size"])
    assert by_bin.index.difference(counts.index).empty
    counts_check = by_bin["size"].reindex(counts.index, fill_value=0)
    assert np.array_equal(counts_check, counts)
    counts_wide = counts.unstack(["Canopy", "Bat"]).dropna()
    assert len(counts_wide) == 134
    keys3 = ["date", "Tower", "HOUR"]
    valid = pd.MultiIndex.from_frame(fg[keys3]).isin(counts_wide.index)
    frame = fg[valid].set_index(keys)[["Number"]].join(by_bin["sum"].rename("buzz")).fillna(0)
    frame = frame.unstack("Canopy")
    frame.columns = ["_".join(c) for c in frame.columns]
    frame = frame.reset_index().rename(columns={"Tower":"station", "HOUR":"hour", "Number_above":"high",
                                                "Number_below":"low", "buzz_above":"buzz_high", "buzz_below":"buzz_low"})
    frame["date"] = frame.date.dt.strftime("%Y-%m-%d")
    yield frame.assign(species=frame.Bat.map(FG), landscape="Nouragues").drop(columns="Bat")

    # Git checkouts may normalize line endings in this repository-owned extract.
    canonical = belarus_path.read_bytes().replace(b"\r\n", b"\n")
    assert sha256(canonical).hexdigest() == "4eb1e4df345f4ac9d78266460c6362add12be1277d9aebe5001234d898b50a5f"
    by = pd.read_csv(belarus_path)
    for station, frame in by.groupby("structure"):
        assert frame.date.nunique() == 7
        yield nightly(frame, ["low", "high"], "height", BY, "Belarus_E1", station)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("greensboro_csv", type=Path)
    parser.add_argument("gomes_dir", type=Path)
    args = parser.parse_args()
    by_path = HERE.parents[1] / "multicontinent_strata_profiles/belarus_matched_nights.csv"
    out = pd.concat(paired_sources(args.greensboro_csv, args.gomes_dir, by_path), ignore_index=True)
    cols = ["landscape", "station", "date", "hour", "species", "low", "high", "buzz_low", "buzz_high"]
    assert not out.duplicated(cols[:5]).any() and out[["low", "high"]].ge(0).all().all()
    out[cols].sort_values(cols[:5]).to_csv(HERE / "paired_windows.csv.gz", index=False,
                                          compression={"method":"gzip", "mtime":0})
