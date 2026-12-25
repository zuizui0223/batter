"""Post-inspection test of the same species contrast in two completely held-out forests."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from forest_validation import data, layers

HERE = Path(__file__).resolve().parent
FORESTS = ["BDFFP","Nouragues"]
SPECIES = ["peropteryx_macrotis","saccopteryx_bilineata"]


def compare(mass):
    rows,cov=data(mass)
    rows=rows[rows.method.eq("acoustic")].dropna(subset=["tip","log_adult_mass_g","log_basilar_mm"])
    target=rows[rows.forest.isin(FORESTS)&rows.species.isin(SPECIES)]
    summaries=[]
    for cutoff in [5,10]:
        train=rows[rows.source.eq("core") & ~rows.forest.isin(FORESTS)
                   & ~rows.species.isin(SPECIES) & (rows.high+rows.low>=cutoff)]
        assert train.forest.nunique()>=2 and train.species.nunique()>=3
        for place,g in target.groupby("forest"):
            g=g.set_index("species").loc[SPECIES].reset_index()
            assert (g.high+g.low>=cutoff).all()
            obs=-np.diff(layers.equal_effort_obs(g))[0]
            for label,cols in [("mass",[]),("mass_and_basilar",["log_basilar_mm"])]:
                q=expit(layers.fitted(train,"ecology",cols,cov)(g))
                gap=q[0]-q[1]
                summaries.append(dict(cutoff=cutoff,forest=place,model=label,mass=mass,
                    train_forests="|".join(sorted(train.forest.unique())),train_species=train.species.nunique(),
                    observed_gap=obs,predicted_gap=gap,gap_mae=abs(gap-obs),zero_gap_mae=abs(obs)))
    return pd.DataFrame(summaries)


if __name__=="__main__":
    pd.concat([compare(m) for m in ["source","audited"]]).to_csv(HERE/"shared_pair.csv",index=False,float_format="%.10g")
