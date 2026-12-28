"""Read the focal pair's fecal constituents from Bravo et al., appendices V and VI."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import pandas as pd
import pymupdf

HERE=Path(__file__).resolve().parent


def main(path):
    assert sha256(path.read_bytes()).hexdigest()=="896ca467a366d3cafbbda6d847ed0dd3fe3fafe2b419e74eb06b8c400868f270"
    with pymupdf.open(path) as pdf:
        words=pdf[-1].get_text("words")
    def midpoint(w):
        return (w[0]+w[2])/2
    rows=[]
    for habitat,ymin,ymax in [("forest",140,225),("gap",522,610)]:
        local=[w for w in words if ymin<w[1]<ymax]
        headers=[w for w in local if w[4] in ["Cecropia","Ficus","Piper","Pulp","Soil","Insects","Und."]
                 or w[4].startswith("Ara./")]
        assert len(headers)==8
        for sp in ["elongatus","hastatus"]:
            y=next(w[1] for w in local if w[4]==sp)
            for v in local:
                if abs(v[1]-y)<2 and v[4].isdigit():
                    label=min(headers,key=lambda w:abs(midpoint(w)-midpoint(v)))
                    assert abs(midpoint(label)-midpoint(v))<4
                    rows.append(dict(site="southeastern_Peruvian_Amazon",habitat=habitat,
                        species="phyllostomus_"+sp,item=label[4],samples_containing=int(v[4])))
    table=pd.DataFrame(rows).sort_values(["habitat","species","item"])
    assert (table.samples_containing.sum(),len(table))==(15,8)
    table.to_csv(HERE/"diet_constituents.csv",index=False,lineterminator="\n")


if __name__=="__main__":
    parser=ArgumentParser();parser.add_argument("pdf",type=Path)
    main(parser.parse_args().pdf)
