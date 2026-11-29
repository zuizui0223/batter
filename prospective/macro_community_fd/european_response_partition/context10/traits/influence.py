"""Omit species from the harmonized profiles after the ten-species fits."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import helmert

from profile import squared_distances


HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "inputs"


def main():
    point = pd.read_csv(INPUT / "points.csv").set_index("species")
    names = point.index.tolist()
    # Retain the original complete-roster draws so the conditioning is unchanged.
    omissions = [()] + [(name,) for name in names] + [("Plecotus auritus","Myotis daubentonii")]
    rows = []
    for scheme in ("block","provider"):
        draws = [pd.read_csv(INPUT/f"{region}_{scheme}_draws.csv")[names].dropna() for region in ("europe","north")]
        for omitted in omissions:
            keep = [name for name in names if name not in omitted]
            H = helmert(len(keep))
            b = point.loc[keep, ["europe","north"]].to_numpy().T@H.T
            observed = np.sum(np.diff(b,axis=0)**2)
            e, n = [d[keep].to_numpy()@H.T for d in draws]
            # Fit-point-centered diagnostic, identical to the main test on all ten.
            null=squared_distances(e-b[0],n-b[1])
            rows.append({"scheme":scheme,"omitted":" + ".join(omitted) or "none","remaining_taxa":len(keep),
                         "observed_squared_norm":observed,"null_95":np.quantile(null,.95),
                         "tail_fraction":(null>=observed).mean()})
    frame=pd.DataFrame(rows)
    frame.to_csv(HERE/"influence.csv",index=False)
    print(frame.loc[frame.remaining_taxa!=9].to_string(index=False))


if __name__=="__main__":
    main()
