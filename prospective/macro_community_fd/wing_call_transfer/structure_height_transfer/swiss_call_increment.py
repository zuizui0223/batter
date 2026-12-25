"""Compare call and wing terms on the frozen Amazon-to-Switzerland acoustic transfer."""
import numpy as np
import pandas as pd

import analyze as a


def evaluate(train, test, kernel):
    train = train.sort_index()
    assert set(train.index).isdisjoint(test.index)
    counts = test[["closed_low", "closed_high"]].to_numpy()
    # The two diet terms of the archived complete model are constant in training.
    assert train[["dphy_plant", "dphy_invertebrate"]].nunique().eq(1).all()
    models = {"base": a.MASS, "wing": a.MASS + ["AR"],
              "call": a.MASS + ["PF", "duration", "Band"], "wing_call": a.FEATURES}
    scores = []
    for model, cols in models.items():
        q = a.height_prob(train, test, cols, kernel)[:, [0, 2]]
        scores.append(dict(model=model, **a.metrics(counts, q / q.sum(axis=1, keepdims=True))))
    return pd.DataFrame(scores)


def main():
    europe, kernel = a.with_traits(False)
    brazil, _ = a.with_traits(True)
    amazon = pd.read_csv(a.PREVIOUS / "profiles.csv").query("forest == 'Amana'")
    amazon = amazon.set_index("species").join(brazil, how="inner")
    raw = pd.read_csv(a.ROOT / "swiss.csv").query("exact")
    swiss = raw.set_index(a.species_key(raw.taxon)).join(europe, how="inner")
    archived = pd.read_csv(a.ROOT / "swiss_vertical.csv").set_index(["threshold", "model"])
    rows = []
    for threshold in (5, 10):
        train = amazon[amazon[a.score.LAYERS].sum(axis=1) >= threshold]
        test = swiss[swiss.closed_low + swiss.closed_high >= threshold]
        panels = [("none", "", train, test)]
        panels += [("train", s, train.drop(s), test) for s in train.index]
        panels += [("test", s, train, test.drop(s)) for s in test.index]
        for side, species, learn, held in panels:
            result = evaluate(learn, held, kernel)
            if side == "none":
                for model, old in [("base", "base"), ("wing_call", "traits")]:
                    metrics = ["pair_clr_mse", "log_loss"]
                    np.testing.assert_allclose(result.set_index("model").loc[model, metrics],
                                               archived.loc[(threshold, old), metrics],
                                               rtol=1e-7, atol=1e-8)
            rows.append(result.assign(threshold=threshold, omitted_from=side,
                                      omitted_species=species, train=len(learn), test=len(held)))
    pd.concat(rows, ignore_index=True).to_csv(a.ROOT / "swiss_call_increment.csv",
                                              index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
