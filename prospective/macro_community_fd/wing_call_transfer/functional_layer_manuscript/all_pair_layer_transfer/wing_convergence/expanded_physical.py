"""Replay the expanded physical-wing support diagnostic from the original ZIP.

Usage: python expanded_physical.py /path/to/physical_wing_original.zip
The JS calculation in the decision used the same inputs; this script is an
independent replay recipe. No new thresholds, no phylogenetic imputation.
"""
from pathlib import Path
from itertools import combinations
from hashlib import sha256
from zipfile import ZipFile
import argparse, io
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
P = HERE.parent
BASE = HERE.parents[2]
EXPECTED = "99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"

def main(archive):
    with ZipFile(archive) as z:
        assert z.testzip() is None
        raw = z.read("primary_LSA_physical.csv")
    assert sha256(raw).hexdigest() == EXPECTED
    w = pd.read_csv(io.BytesIO(raw))
    w["id"] = w["scientificName.iucn"].str.strip().str.lower().str.replace(r"\s+", "_", regex=True)
    assert len(w)==280 and w.id.is_unique
    w = w.set_index("id")
    old = pd.read_csv(BASE / "outputs/macro_foraging_wings/species.csv").set_index("id")
    cols = ["AR","WL_N_m2","mass_g_physical"]
    np.testing.assert_allclose(old[cols],w.loc[old.index,cols],rtol=1e-10,atol=1e-10)
    f = pd.read_csv(P/"field_inventory.csv")
    with np.load(P/"node_ages.npz") as z:
        names = list(z["names"])
        ages = z["ages_ma"]
    idx = {s:i for i,s in enumerate(names)}
    f = f[(f.records>=5)&f.tree_match&f.species.isin(names)&f.species.isin(w.index)]
    old_f=f[f.species.isin(old.index)]
    scale=np.log(w.loc[old_f.species.unique(),cols[:2]]).std(ddof=0)
    np.testing.assert_allclose(scale,[.1391379451367019,.37164087296268034],rtol=1e-10)
    print("Species",old_f.species.nunique(),f.species.nunique())
    print("New",sorted(set(f.species)-set(old_f.species)))
    lo,hi=.9253067497594297,2.448463073183959
    rows=[]
    for (method,forest,condition),g in f[f.forest.ne("PedrasGrandes")].groupby(["method","forest","condition"]):
        for a,b in combinations(g.itertuples(),2):
            x,y=w.loc[a.species],w.loc[b.species]
            av=ages[:,idx[a.species],idx[b.species]]
            d=np.linalg.norm(np.log(x[cols[:2]].astype(float)/y[cols[:2]].astype(float))/scale)
            gap=abs(np.log((a.high+.5)/(a.low+.5))-np.log((b.high+.5)/(b.low+.5)))
            rows.append(dict(method=method,forest=forest,condition=condition,
                pair="|".join(sorted([a.species,b.species])),d=d,gap=gap,age=av.mean(),
                near=(av<=10).sum()>=16,far=(av>=25).sum()>=16,
                minimum=min(a.records,b.records),new=(a.species not in old.index or b.species not in old.index)))
    r=pd.DataFrame(rows)
    assert (len(r),r.pair.nunique(),int(r.new.sum()))==(515,324,133)
    assert (len(r[~r.new]),r[~r.new].pair.nunique())==(382,240)
    print("Near pairs")
    print(r[r.near].drop_duplicates("pair")[["pair","age","d","new"]].to_string(index=False))
    for label,g in [("all",r),("strict10",r[r.minimum>=10])]:
        for method,h in g.groupby("method"):
            for cat in ("near","far"):
                v=h[h[cat]]
                a,b=v[v.d<=lo],v[v.d>=hi]
                dif=(b.groupby("forest").gap.mean()-a.groupby("forest").gap.mean()).dropna()
                print(label,method,cat,len(v),v.pair.nunique(),len(a),len(b),
                    a.pair.nunique(),b.pair.nunique(),len(dif),int((dif>0).sum()),dif.mean())
                print(dif.to_string())
if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("archive",type=Path)
    main(ap.parse_args().archive)
