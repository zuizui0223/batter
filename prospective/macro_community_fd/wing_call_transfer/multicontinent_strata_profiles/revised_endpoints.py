"""Replay the earlier 4-continent endpoint design after two documented input corrections."""
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
import subprocess
import sys

import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "multicontinent_observed_strata"
OUT = ROOT / "revised_two_layer"


def run(tree_zip=None):
    OUT.mkdir(exist_ok=True)
    field = pd.read_csv(OLD/"records.csv")
    field.species = field.species.replace({"myotis_daubentoni":"myotis_daubentonii"})
    profile = pd.read_csv(ROOT/"profiles.csv").query("forest == 'Amana'").copy()
    # This replaces the five existing rows. It does not add a landscape or duplicate the five taxa.
    field = field[field.study.ne("Marques")]
    patch = profile.rename(columns={"ground":"lower","canopy":"upper"}).assign(
        method="acoustic",landscape="Amana",study="Marques",context="forest",unit="bat_passes",above_canopy=False)
    field = pd.concat([field, patch[field.columns]],ignore_index=True)
    assert not field.duplicated(["study","context","species"]).any()
    before = pd.read_csv(OLD/"traits.csv").set_index("species")
    current = pd.read_csv(ROOT/"traits.csv").set_index("species")
    common = before.index.intersection(current.index)
    pd.testing.assert_frame_equal(before.loc[common],current.loc[common],check_exact=False)
    traits = pd.concat([before.loc[~before.index.isin(current.index)],current]).loc[sorted(set(field.species))]
    with TemporaryDirectory(prefix="batter-two-layer-") as tmp:
        t = Path(tmp)
        traits.to_csv(t/"traits.csv")
        field.to_csv(t/"records.csv",index=False)
        if tree_zip:
            subprocess.run([sys.executable,"-B",str(OLD/"make_phylogeny.py"),str(tree_zip),str(t)],check=True)
            copyfile(t/"phylogeny.npz",OUT/"phylogeny.npz")
        else:
            copyfile(OUT/"phylogeny.npz",t/"phylogeny.npz")
        copyfile(OLD/"score.py",t/"score.py")
        subprocess.run([sys.executable,"-B",str(t/"score.py")],check=True)
        for prefix in ["","inside_acoustic_"]:
            for file in ["coverage.csv","continent_scores.csv"]:
                copyfile(t/(prefix+file),OUT/(prefix+file))
        with np.load(t/"phylogeny.npz") as k:
            tip_count = len(k["names"])
        audit = dict(species_contexts=len(field),species=field.species.nunique(),included_in_tree=tip_count,
                     forests=field.landscape.nunique(),studies=field.study.nunique(),continents=field.continent.nunique(),
                     contexts=len(field[["study","context"]].drop_duplicates()),nonzero_species=field.loc[(field.upper+field.lower)>0,"species"].nunique())
        pd.DataFrame([audit]).to_csv(OUT/"inventory.csv",index=False)


if __name__ == "__main__":
    run(*sys.argv[1:])
