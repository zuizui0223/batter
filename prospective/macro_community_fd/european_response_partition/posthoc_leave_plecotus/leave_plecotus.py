"""Post hoc leave-Plecotus diagnostic for European R50 second-stage models.

Uses the existing jointly fitted slopes and joint bootstrap covariance from
the 14-species first stage. Recenter retained slopes at each fitted contrast
and standardize the wing trait on each training set. Run with single-thread
BLAS. The input directory is european_response_partition in the repository.
"""
import argparse
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

OMIT = "Plecotus auritus"


def main(root, out, refit_data=None):
    sys.path.insert(0, str(root / "partition"))
    from fit import fit, read_inputs
    result = {}
    for mode in ["spatial", "provider"]:
        args = SimpleNamespace(
            point=root/"eu/results/point.csv", cov=root/f"eu/results/{mode}_covariance.csv",
            traits=root/"traits/traits.csv", trees=root/"traits/phylo_covariance.npz")
        y, S, x, genera, names, trees, _ = read_inputs(args)
        reference = json.loads((root/f"partition/{mode}/model.json").read_text())
        check = fit(y, S, x, trees, np.arange(len(y)), [], True, True, .1)
        ref_fit = next(m for m in reference["fits"] if m["model"]=="AR+Brownian" and m["prior_scale"]==.1)
        for k, v in check["finite_roster_latent_share_means"].items():
            assert np.isclose(v, ref_fit["finite_roster_latent_share_means"][k], atol=1e-9)
        keep = np.array(names)!=OMIT
        assert keep.sum()==13
        S, trees = S[keep][:, keep], trees[:, keep][:, :, keep]
        y, genera, x = y[keep], genera[keep], x[keep]
        if refit_data is not None:
            retained = np.array(names)[keep].tolist()
            data = pd.read_csv(refit_data/"point.csv",dtype={"species_key":str})
            data = data[data.axis=="r50"].set_index("species").loc[retained]
            assert len(data)==13 and list(data.index)==retained
            y = data.estimate.to_numpy()
            assert abs(y.sum())<1e-8
            labels = ["r50:"+s for s in data.species_key]
            cv = pd.read_csv(refit_data/f"{mode}_covariance.csv", index_col=0)
            S = cv.loc[labels,labels].to_numpy()
        y = y - y.mean()
        ind = np.arange(len(y))
        model = fit(y, S, x, trees, ind, [], True, True, .1)
        fine = fit(y, S, x, trees, ind, [], True, True, .1, counts=(63,33))
        assert max(abs(fine[k]-model[k]) for k in ["beta_mean","tau_mean","lambda_mean"]) < .002
        mse = {}
        by_genus = {}
        for name, trait, phylo in [("IID",False,False),("Brownian",False,True),("AR+Brownian",True,True)]:
            folds = {}
            for g in sorted(set(genera)):
                test=ind[genera==g]
                train=ind[genera!=g]
                pred, obs = fit(y, S, x, trees, train, test, trait, phylo, .1)
                folds[g] = float(np.mean((pred-obs)**2))
            by_genus[name] = folds
            mse[name] = float(np.mean(list(folds.values())))
        pct = lambda new,old: 100*(mse[new]/mse[old]-1.)
        result[mode] = dict(n_taxa=len(y), n_genera=len(set(genera)), n_trees=len(trees),
                            omission=OMIT, scope=("both stages" if refit_data else "second stage only"), model=model, genus_equal_mse=mse, genus_mse=by_genus,
                            phylogeny_vs_iid_mse_percent=pct("Brownian","IID"),
                            ar_plus_phylogeny_vs_phylogeny_mse_percent=pct("AR+Brownian","Brownian"),
                            n_genera_improving_phylogeny=sum(by_genus["Brownian"][g]<v for g,v in by_genus["IID"].items()))
        print(mode, result[mode], flush=True)
    out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--refit-data", type=Path, help="First-stage refit directory for the retained 13 taxa")
    args=parser.parse_args()
    main(args.root.resolve(),args.out,args.refit_data)
