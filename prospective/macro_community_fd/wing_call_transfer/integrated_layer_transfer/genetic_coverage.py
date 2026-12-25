"""Match published genetic-sampling localities to the paired height roster (locality, not country)."""
from argparse import ArgumentParser
from pathlib import Path
import sys
from zipfile import ZipFile

import pandas as pd

from transfer import HERE, layers

sys.path.insert(0, str(HERE.parent / "sister_species_layers"))
from extract_sisters import dated_pairs


def main(work):
    field, _, _ = layers.inputs()
    external = pd.read_csv(HERE / "external.csv").query("exact")
    field = pd.concat([field, external]).query("low+high>=5")
    # Published study locations. No geolocated genetic series identified for the three
    # detected sister pairs in the sources for this audit; missing values are not zeros.
    candidates = [
        ("phyllostomus_elongatus","phyllostomus_hastatus",None,None),
        ("diclidurus_albus","diclidurus_ingens",None,None),
        ("chrotopterus_auritus","vampyrum_spectrum",None,None),
        ("myotis_blythii","myotis_myotis","Le Bourg-d'Oisans (French Alps)","10.5061/dryad.g53d0"),
        ("pipistrellus_pipistrellus","pipistrellus_pygmaeus","Polish colonies","10.1139/z2012-092"),
    ]
    species = {s for a,b,_,_ in candidates for s in (a,b)}
    with ZipFile(work / "phylacine_release.zip") as z:
        ages = dated_pairs(z,species)
    rows = []
    countries = dict(Amana="BR", BDFFP="BR", Catuaba="BR", RioDoce="BR", Makiling="PH",
                     Palanan="PH", Aargau="CH", Thayatal="AT", Bavarian="DE", Belarus_E1="BY")
    genetic_country = {"10.5061/dryad.g53d0":"FR", "10.1139/z2012-092":"PL"}
    for a,b,locality,doi in candidates:
        places = field[field.species.isin([a,b])].groupby(["forest","method"]).species.nunique()
        shared = ["/".join(k) for k in places[places.eq(2)].index]
        same_country = {forest for forest, _ in places[places.eq(2)].index
                        if countries[forest] == genetic_country.get(doi)}
        # No accepted candidate shares even a country. If that changes, verify coordinates.
        assert not same_country
        rows.append(dict(a=a,b=b,sister_trees=len(ages[tuple(sorted([a,b]))]),tree_total=1000,
                         paired_height_sites="|".join(shared),genetic_locality=locality,genetic_source=doi,
                         paired_sites_in_genetics_country=len(same_country) if doi else None))
    pd.DataFrame(rows).to_csv(HERE / "genetic_coverage.csv",index=False)


if __name__ == "__main__":
    ap=ArgumentParser()
    ap.add_argument("work",type=Path)
    main(ap.parse_args().work)
