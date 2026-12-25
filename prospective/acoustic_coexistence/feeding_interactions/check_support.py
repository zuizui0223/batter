"""Independently check raw timestamp windows and identify which comparisons inform scores."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from prepare_events import fg_data, sabah_data, COMPLEX
from score import Matched, train, predict, describe

OUT = Path(__file__).resolve().parent


def overlap(a, b):
    return max(max(0, min(u, v)-max(l, m))/(max(u, v)-min(l, m))
               for l, u in a for m, v in b)


def check_windows(g, bands, rows):
    # Use literal timestamp filtering and individual preceding records instead of binary searches.
    for row in rows.itertuples():
        bout = g[g.bout == row.bout]
        focal = bout[bout.file.astype(str).eq(str(row.file)) & bout.species.eq(row.species)]
        assert len(focal) == 1 and int(focal.buzz.iloc[0]) == row.buzz
        t = focal.t.iloc[0]
        prev = bout[(bout.t >= t - pd.Timedelta(seconds=row.seconds)) & (bout.t < t)]
        known = {k: v for k, v in bands.items() if k != COMPLEX or "complex" in row.roster}
        foreign = prev[prev.species.isin(known) & prev.species.ne(row.species)]
        expected = sum(overlap(known[row.species], known[tax]) for tax in foreign.species)
        number = len(foreign)
        if "FMQCF" in row.roster:
            proxy = prev[(prev.species == "unresolved") & (prev.Call_type == "FMQCF")
                         & (prev.Av_Low_freq > 0) & (prev.Av_High_freq > prev.Av_Low_freq)]
            number += len(proxy)
            expected += sum(overlap(known[row.species], [(v.Av_Low_freq, v.Av_High_freq)])
                            for v in proxy.itertuples())
        assert np.isclose(expected, row.overlap, atol=1e-9)
        assert prev.file.nunique() == row.all_files and number == row.others
        assert (prev.species == row.species).sum() == row.own


def main(cache):
    f = pd.read_csv(OUT/"pass_features.csv.gz", dtype={"file": str})
    checks = {}
    coverage = []
    single_taxon = []
    for place, (g, bands, _) in [("Nouragues", fg_data(cache)), ("Sabah", sabah_data(cache))]:
        source = f[f.landscape.eq(place)]
        for (span, roster), subset in source.groupby(["seconds", "roster"]):
            positive = subset[subset.overlap > 1e-9]
            samp = pd.concat([subset.sample(min(50,len(subset)),random_state=818),
                              positive.sample(min(12,len(positive)),random_state=406)])
            samp = samp.drop_duplicates(["file", "species", "bout"])
            check_windows(g, bands, samp)
            checks[f"{place}:{span}:{roster}"] = len(samp)
        keep = source[source.seconds.eq(60) & source.roster.eq("exact")]
        panel = Matched(keep, "overlap")
        for keys, cells in panel.sets.groupby(["site", "layer", "species"]):
            coverage.append(dict(landscape=place, site=keys[0], layer=keys[1], focal=keys[2],
                                 **describe(cells)))
        if place == "Nouragues":
            for label, data in [("all", keep), ("single_species_file", keep[keep.one_taxon_file])]:
                p = Matched(data, "overlap")
                for night in p.sets.night.unique():
                    test = p.sets.night.eq(night)
                    row = p.select(test)
                    single_taxon.append(dict(filter=label, held_night=night, **describe(row[3]),
                                             **predict(row, train(p.select(~test)))))
    full = pd.read_csv(OUT/"matched_scores.csv")
    held = full[(full.scenario == "exact_60_overlap") & (full.validation == "held_night")
                & (full.train == "Nouragues")].sort_values("target")
    single = pd.DataFrame(single_taxon)
    assert np.allclose(held.gain, single[single["filter"]=="all"].sort_values("held_night").gain)
    assert (full.loc[(full.scenario=="exact_60_overlap") &
                     (full.validation=="other_landscape"), "exposure_contribution"].abs()<1e-9).all()
    pd.DataFrame(coverage).to_csv(OUT/"species_block_support.csv", index=False)
    single.to_csv(OUT/"single_species_file_scores.csv", index=False, float_format="%.10g")
    (OUT/"window_checks.json").write_text(json.dumps(checks,indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("cache",type=Path)
    with threadpool_limits(1):
        main(parser.parse_args().cache)
