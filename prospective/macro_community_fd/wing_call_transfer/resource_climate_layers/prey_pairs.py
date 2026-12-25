"""Link each of the six source-audited Finnish prey pairs to eligible independent forest surveys."""
from pathlib import Path
import pandas as pd

HERE=Path(__file__).resolve().parent
species=["myotis_daubentonii","eptesicus_nilssonii","myotis_brandtii","plecotus_auritus"]
# Combinations in the order of B4 table, with shared and union counts of Lepidoptera prey units.
pairs=[(0,1,84,218),(0,2,116,228),(0,3,112,218),(1,2,96,210),(1,3,95,197),(2,3,108,226)]
records=pd.read_csv(HERE/"field.csv")
records=records[records.method.eq("acoustic") & ((records.low+records.high)>=5)]
results=[]
for a,b,shared,union in pairs:
    x=records[records.species.eq(species[a])].merge(records[records.species.eq(species[b])],
                         on=["forest","method","effort_ratio"],suffixes=("_a","_b"),validate="one_to_one")
    if x.empty:
        results.append(dict(a=species[a],b=species[b],shared=shared,union=union))
    for r in x.itertuples():
        assert r.effort_ratio==1
        results.append(dict(a=species[a],b=species[b],shared=shared,union=union,forest=r.forest,
                          low_a=r.low_a,high_a=r.high_a,low_b=r.low_b,high_b=r.high_b,
                          observed_gap=abs(r.high_a/(r.low_a+r.high_a)-r.high_b/(r.low_b+r.high_b))))
pd.DataFrame(results).to_csv(HERE/"documented_prey_pairs.csv",index=False,float_format="%.9g")
