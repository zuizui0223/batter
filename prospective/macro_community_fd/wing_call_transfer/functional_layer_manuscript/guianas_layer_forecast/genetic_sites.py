"""Match public host-species voucher metadata to the 1997 Iwokrama capture survey."""
from argparse import ArgumentParser
from datetime import datetime
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from xml.etree import ElementTree

import pandas as pd
from pyproj import Geod

from forecast import HERE,save

GENUS = "Phyllostomus"
EPITHETS = ["elongatus","hastatus"]
ALIASES = {"Iwokrama Field Station":"Iwokrama_Field_Station","Cow Fly Camp":"Cowfly_Camp","38 Mile Camp":"38_Mile_Camp",
           "Gorge Camp":"Gorge_Camp","Turtle Mountain":"Turtle_Mountain","Pakatau Falls":"Pakatau_Falls",
           "'S' Falls":"S_Falls","Three Mile Camp":"Three_Mile_Camp","Clearwater Camp":"Clearwater_Camp"}
GEOD=Geod(ellps="WGS84")


def fetch(cache):
    import json
    base="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    for species in EPITHETS:
        term=f"{GENUS} {species}[Organism] AND (Guyana[All Fields] OR Guiana[All Fields])"
        url=base+"esearch.fcgi?"+urlencode(dict(db="nuccore",term=term,retmode="json",retmax=10000))
        with urlopen(Request(url,headers={"User-Agent":"bat-layer-research"}),timeout=60) as handle:
            search=json.load(handle)["esearchresult"]
        ids=search["idlist"]
        assert int(search["count"])==len(ids)
        time.sleep(.45)
        url=base+"efetch.fcgi?"+urlencode(dict(db="nuccore",id=",".join(ids),rettype="gb",retmode="xml"))
        with urlopen(url,timeout=60) as handle:
            (cache/(species+".xml")).write_bytes(handle.read())
        time.sleep(.45)


def parse(cache):
    out=[]
    for sp in EPITHETS:
        for rec in ElementTree.parse(cache/(sp+".xml")).getroot():
            source=rec.find(".//GBFeature[GBFeature_key='source']")
            tags={q.findtext("GBQualifier_name"):q.findtext("GBQualifier_value") for q in source.findall(".//GBQualifier")}
            exact=tags["organism"]==GENUS+" "+sp
            assert exact
            name=tags.get("geo_loc_name",tags.get("country",""))
            xy=re.fullmatch(r"([\d.]+) ([NS]) ([\d.]+) ([EW])",tags.get("lat_lon",""))
            record=rec.findtext("GBSeq_definition","")
            out.append(dict(species=sp,accession=rec.findtext("GBSeq_accession-version"),locality=name,
                       lat=(float(xy[1])*(1 if xy[2]=="N" else -1)) if xy else None,
                       lon=(float(xy[3])*(1 if xy[4]=="E" else -1)) if xy else None,
                       voucher=tags.get("specimen_voucher"),date=tags.get("collection_date"),
                       organelle=tags.get("organelle"),marker=("COI" if re.search(r"\bCO[I1]\b|oxidase subunit (?:I|1)\b",record,re.I)
                           else "12S" if "12S" in record else "cytb" if "cytochrome b" in record else record)))
    save(out,"genbank_metadata.csv")


def main():
    m=pd.read_csv(HERE/"genbank_metadata.csv",keep_default_na=False)
    assert m.accession.is_unique
    sites=pd.read_csv(HERE/"site_coordinates.csv").query("forest=='Iwokrama'").set_index("site")
    rows=[]
    nearby=[]
    for r in m.itertuples():
        name=r.locality.lower()
        if not name.startswith("guyana:") or not r.lat or not r.lon: continue
        distances=[]
        for word,site in ALIASES.items():
            t=sites.loc[site]
            _,_,dist=GEOD.inv(t.lon,t.lat,float(r.lon),float(r.lat))
            distances.append((dist,site))
            if dist>2000 or word.lower() not in name:continue
            try: date=datetime.strptime(r.date,"%d-%b-%Y")
            except ValueError: date=None
            rows.append(dict(species=r.species,accession=r.accession,voucher=r.voucher,site=site,
                        km=dist/1000,date=date.date().isoformat() if date else None,
                        same_year=date.year==1997 if date else False,marker=r.marker,organelle=r.organelle))
        distance,station=min(distances)
        if distance<=2000 and r.date.endswith("1997") and r.voucher:
            nearby.append(dict(species=r.species,accession=r.accession,locality=r.locality,
                      station=station,km=distance/1000,date=r.date,voucher=r.voucher,marker=r.marker))
    save(rows,"matched_vouchers.csv")
    frame=pd.DataFrame(rows)
    stats=[]
    near=pd.DataFrame(nearby)
    # The two species must share a locality string and date with each other. A station can carry a different name.
    for (station,locality,date),g in near.groupby(["station","locality","date"]):
        a,b=[g[g.species==sp] for sp in EPITHETS]
        if a.empty or b.empty: continue
        stats.append(dict(nearest_survey_station=station,genbank_locality=locality,date=date,max_station_km=g.km.max(),
                   both_exact_station_names=g.accession.isin(frame.accession).all(),elongatus_vouchers=a.voucher.nunique(),
                   hastatus_vouchers=b.voucher.nunique(),elongatus_accessions="|".join(a.accession),
                   hastatus_accessions="|".join(b.accession)))
    fields=["nearest_survey_station","genbank_locality","date","max_station_km","both_exact_station_names",
            "elongatus_vouchers","hastatus_vouchers","elongatus_accessions","hastatus_accessions"]
    save(pd.DataFrame(stats,columns=fields),"shared_voucher_dates.csv")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--source-cache",type=Path)
    ap.add_argument("--refresh",action="store_true")
    args=ap.parse_args()
    if args.refresh:
        if not args.source_cache:ap.error("--refresh requires --source-cache")
        fetch(args.source_cache)
    if args.source_cache:parse(args.source_cache)
    main()
