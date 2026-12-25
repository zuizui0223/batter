"""Compare range-level environmental drivers and audit overlap with the field panel."""
import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE_SHA = "63cfbf197901e11cdba45bdec21a02c5bc1e1493172506598536ba4a82f92835"
TAXON = ["region", "family", "genus", "species"]
BASE = ["centroid_row", "centroid_col", "log_cells", "climate_area", "GEDI_area",
        "mean_log1p_RH98_count", "mean_log1p_PAVD_count"]
CLIMATE = ["bio1", "bio4", "bio12", "bio15"]
STRUCTURE = ["log1p_RH98", "cover", "log1p_PAI"]
MODELS = {"mean": [], "base": BASE, "climate": BASE + CLIMATE,
          "structure": BASE + STRUCTURE, "both": BASE + CLIMATE + STRUCTURE}
# V4 coordinate rectangles inherited by V71; Makiling lies below East Asia's 15 N cutoff.
FIELD_REGION = {
    "Amana": "South_America", "BDFFP": "South_America", "Catuaba": "South_America",
    "Nouragues": "South_America", "RioDoce": "South_America",
    "Greensboro": "North_America", "Palanan": "East_Asia",
}


def prepare(source):
    if sha256(source.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError("Unexpected V72 all-band exposure.csv digest")
    frame = pd.read_csv(source)
    assert len(frame) == 2004 and not frame.duplicated(["design", "region", "species"]).any()
    frame["log_cells"] = np.log(frame.supported_cells)
    cols = TAXON + ["design", "eta_delta"] + MODELS["both"]
    short = frame[frame.band == "short"][cols].copy()
    assert len(short) == 477 and not short.isna().any().any()
    short.to_csv(HERE / "short_environment.csv", index=False, float_format="%.16g")
    bands = frame[frame.design == "cell"][["region", "species", "band"]]
    bands.to_csv(HERE / "region_species_bands.csv", index=False)


def weights(group):
    """Equal regions, then families, genera and species within each parent."""
    w = np.full(len(group), 1 / group.region.nunique())
    for p in range(1, len(TAXON)):
        w /= group.groupby(TAXON[:p])[TAXON[p]].transform("nunique").to_numpy()
    np.testing.assert_allclose(w.sum(), 1.)
    return w


def predict(train, test, w, features):
    y = 100 * train.eta_delta.to_numpy()
    mean = w @ y
    if not features:
        return np.full(len(test), mean)
    x = train[features].to_numpy()
    center = w @ x
    sd = np.sqrt(w @ ((x - center) ** 2))
    keep = sd > 1e-10
    z = (x[:, keep] - center[keep]) / sd[keep]
    znew = (test[features].to_numpy()[:, keep] - center[keep]) / sd[keep]
    gram = z.T @ (w[:, None] * z)
    beta = np.linalg.solve(gram + 0.1 * np.eye(gram.shape[0]), z.T @ (w * (y - mean)))
    return mean + znew @ beta


def score(frame):
    scores = []
    for design, group in frame.groupby("design"):
        for scheme in ["genus", "region_genus"]:
            held = "genus" if scheme == "genus" else "region"
            folds = []
            for label, test in group.groupby(held):
                train = group[(group[held] != label) & ~group.genus.isin(test.genus)]
                assert len(train) and set(train.species).isdisjoint(test.species)
                if scheme == "region_genus":
                    assert set(train.region).isdisjoint(test.region)
                w = weights(train)
                out = test[TAXON].copy()
                for model, features in MODELS.items():
                    out[model] = (predict(train, test, w, features) - 100 * test.eta_delta) ** 2
                folds.append(out)
            scored = pd.concat(folds)
            assert len(scored) == 159 and not scored.duplicated(["region", "species"]).any()
            for region, rows in [("ALL", scored), *scored.groupby("region")]:
                errors = weights(rows) @ rows[list(MODELS)].to_numpy()
                scores.append(dict(design=design, holdout=scheme, region=region, n=len(rows),
                                   **dict(zip(MODELS, errors))))
    return pd.DataFrame(scores)


def audit_field():
    pairs = pd.read_csv(HERE.parent / "niche_complementarity/forest_pairs.csv")
    cols = ["forest", "method"]
    field = pd.concat([pairs[cols + [k]].rename(columns={k: "species"})
                       for k in ["a", "b"]]).drop_duplicates()
    assert len(field) == 159 and field.species.nunique() == 89
    names = pd.read_csv(HERE.parent / "niche_complementarity/horizontal_support.csv")
    field = field.merge(names[["species", "range_name"]], validate="many_to_one")
    field["region"] = field.forest.map(FIELD_REGION)
    bands = pd.read_csv(HERE / "region_species_bands.csv").rename(columns={"species": "range_name"})
    matched = field.merge(bands, on=["region", "range_name"], how="left", validate="many_to_one")
    matched["coverage"] = matched.band.fillna("no_admitted_range")
    matched.loc[matched.region.isna(), "coverage"] = "outside_regional_frame"
    return matched.sort_values(cols + ["species"])[cols + ["species", "range_name", "region", "coverage"]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Optionally rebuild inputs from V72 exposure.csv")
    args = parser.parse_args()
    if args.source:
        prepare(args.source)
    scores = score(pd.read_csv(HERE / "short_environment.csv"))
    scores.to_csv(HERE / "held_scores.csv", index=False, float_format="%.12g")
    audit_field().to_csv(HERE / "field_match.csv", index=False)
