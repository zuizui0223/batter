"""Repeat forest and genus holdouts with observed-only global AR and call peak frequency."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import sys
import numpy as np
import pandas as pd
from predict import BASE, HERE, captures, fit

sys.path.insert(0,str(BASE/"sister_species_layers"))
from dated_layers import extract


def prepare(source, work):
    assert sha256(source.read_bytes()).hexdigest()=="5c21f59c45b970047edf040a9702cbdf72c8cf5a5aa8c4f3da62d41e19826023"
    raw=pd.read_csv(source)
    raw["species"]=raw.Binomial2019.str.lower().str.strip().str.replace(" ","_")
    assert raw.species.is_unique
    raw=raw.rename(columns={"aspect.ratio":"aspect_ratio","peak.f":"peak_khz"})
    f=captures()
    obs=pd.read_csv(HERE/"exact_pair_counts.csv")
    taxa=set(f.species)|set(obs.a)|set(obs.b)
    with ZipFile(work/"phylacine_release.zip") as z:
        mass=pd.read_csv(z.open("Data/Traits/Trait_data.csv"),encoding="latin1")
    mass["species"]=mass["Binomial.1.2"].str.lower().str.replace(" ","_")
    raw=raw.merge(mass[["species","Mass.g"]].rename(columns={"Mass.g":"mass_g"}),validate="one_to_one")
    keep=raw[raw.species.isin(taxa)&raw[["mass_g","aspect_ratio","peak_khz"]].gt(0).all(axis=1)]
    keep=keep[["species","mass_g","aspect_ratio","peak_khz","aspect.ratio_ref","peak.f_ref"]].sort_values("species")
    keep.to_csv(HERE/"global_field_traits.csv",index=False,lineterminator="\n")
    extract(work, keep.species, HERE/"global_field_ages.npz")


def main():
    traits=pd.read_csv(HERE/"global_field_traits.csv").set_index("species")
    with np.load(HERE/"global_field_ages.npz") as z:
        ages=z["ages_ma"];names=z["names"].tolist()
    K=pd.DataFrame((1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0),index=names,columns=names)
    traits=traits.loc[traits.index.intersection(names)]
    f=captures();obs=pd.read_csv(HERE/"exact_pair_counts.csv")
    out=[]
    for cut in [1,5,10]:
        eligible=obs[obs.minimum.ge(cut)&obs.a.isin(traits.index)&obs.b.isin(traits.index)]
        frame=f[(f.low+f.high>=cut)&f.species.isin(traits.index)]
        for r in eligible.itertuples():
            excluded={s.split("_")[0] for s in (r.a,r.b)}
            train=frame[~frame.species.str.split("_").str[0].isin(excluded)&frame.forest.ne(r.forest)]
            train=train[train.groupby("forest").species.transform("size")>=2]
            assert train.forest.nunique()>=2 and train.species.nunique()>=3
            for model,cols in {"BM_mass":[],"wing":["aspect_ratio"],"call_peak":["peak_khz"],
                               "wing_peak":["aspect_ratio","peak_khz"]}.items():
                gap,_,_=fit(train,[r.a,r.b],traits,K,cols)
                out.append(dict(minimum=cut,a=r.a,b=r.b,forest=r.forest,condition=r.condition,
                    model=model,training_species=train.species.nunique(),training_forests=train.forest.nunique(),
                    predicted=gap,observed=r.observed,abs_error=abs(gap-r.observed),
                    informative=(r.low_a+r.low_b>0) and (r.high_a+r.high_b>0)))
    tab=pd.DataFrame(out)
    tab.to_csv(HERE/"global_field_scores.csv",index=False,float_format="%.10g",lineterminator="\n")
    print(tab[tab.minimum.eq(5)].groupby(["a","b","model"]).abs_error.mean().to_string())


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--source",type=Path)
    ap.add_argument("--work",type=Path)
    args=ap.parse_args()
    if args.source: prepare(args.source,args.work)
    main()
