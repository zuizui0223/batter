"""Separate changes to the training set from changes to the scored species roster."""
from pathlib import Path
import pandas as pd
from field_checks import errors

HERE=Path(__file__).resolve().parent
d=pd.read_csv(HERE/"predictions.csv")
d=d[(d.method=="acoustic") & (d.split=="forest") & (d.endpoint=="activity")
    & (d.trait=="calls") & (d.baseline=="wing")]
rows=[]
for (forest,source),g in d.groupby(["forest","source"]):
    a,b=[g[g.cutoff==n].set_index("species") for n in [5,10]]
    shared=a.index.intersection(b.index).sort_values()
    if len(shared)<2:
        continue
    assert a.loc[shared,["low","high"]].equals(b.loc[shared,["low","high"]])
    for cutoff,part in [(5,a),(10,b)]:
        part=part.loc[shared]
        ref,model,zero=errors(part,part.effort_ratio)
        rows.append(dict(forest=forest,source=source,training_cutoff=cutoff,shared_species=len(shared),
                         species="|".join(shared),ref_mae=ref,model_mae=model,zero_mae=zero,gap_gain=ref-model))
pd.DataFrame(rows).to_csv(HERE/"threshold_matched.csv",index=False,float_format="%.10g")
