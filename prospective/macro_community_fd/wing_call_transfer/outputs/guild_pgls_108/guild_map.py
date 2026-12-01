"""Foraging-guild assignment (Denzinger & Schnitzler 2013, Front. Physiol. 4:164).

Written BEFORE merging any trait values. Assignments use published guild descriptions
and natural-history knowledge at genus level, with species-level exceptions for Myotis.
Codes:
  OA  open-space aerial            -> clutter level 'open'
  EA  edge-space aerial            -> 'edge'
  ET  edge-space trawling          -> 'edge'
  NF  narrow-space flutter-detect  -> 'narrow'
  NG  narrow-space active gleaning -> 'narrow'
  PG  narrow-space passive gleaning of plant food / blood (excluded from primary)
uncertain=True marks assignments that are debated or rest on thin information.
"""

GENUS = {
    # open-space aerial
    "austronomus": ("OA", False), "chaerephon": ("OA", False), "molossus": ("OA", False),
    "mops": ("OA", False), "tadarida": ("OA", False), "nyctalus": ("OA", False),
    "lasiurus": ("OA", False), "taphozous": ("OA", False), "saccolaimus": ("OA", False),
    "rhinopoma": ("OA", True), "vespertilio": ("OA", True), "scoteanax": ("OA", True),
    # edge-space aerial
    "pipistrellus": ("EA", False), "chalinolobus": ("EA", False), "vespadelus": ("EA", False),
    "neoromicia": ("EA", False), "scotophilus": ("EA", False), "falsistrellus": ("EA", False),
    "glauconycteris": ("EA", True), "laephotis": ("EA", True), "scotorepens": ("EA", False),
    "scotoecus": ("EA", True), "miniopterus": ("EA", True), "barbastella": ("EA", True),
    "lasionycteris": ("EA", True), "saccopteryx": ("EA", False), "pteronotus": ("EA", False),
    "rhynchonycteris": ("EA", True), "thyroptera": ("EA", True), "eptesicus": ("EA", False),
    # edge-space trawling
    "noctilio": ("ET", False),
    # narrow-space flutter detecting (CF-FM)
    "rhinolophus": ("NF", False), "hipposideros": ("NF", False), "aselliscus": ("NF", False),
    "cloeotis": ("NF", False),
    # narrow-space active gleaning
    "plecotus": ("NG", False), "corynorhinus": ("NG", False), "idionycteris": ("NG", True),
    "nycteris": ("NG", False), "lavia": ("NG", True), "antrozous": ("NG", False),
    "nyctophilus": ("NG", False), "macrotus": ("NG", False), "micronycteris": ("NG", False),
    "trachops": ("NG", False), "kerivoula": ("NG", True),
    # plant / blood feeders (passive gleaning) - excluded from primary insectivore analysis
    "artibeus": ("PG", False), "carollia": ("PG", False), "chiroderma": ("PG", False),
    "sturnira": ("PG", False), "uroderma": ("PG", False), "vampyrodes": ("PG", False),
    "anoura": ("PG", False), "choeronycteris": ("PG", False), "glossophaga": ("PG", False),
    "desmodus": ("PG", False), "phyllostomus": ("PG", True),
}

MYOTIS = {
    "myotis_bechsteinii": ("NG", False), "myotis_emarginatus": ("NG", False),
    "myotis_nattereri": ("NG", False), "myotis_evotis": ("NG", False),
    "myotis_thysanodes": ("NG", False), "myotis_myotis": ("NG", False),
    "myotis_blythii": ("NG", False), "myotis_chinensis": ("NG", True),
    "myotis_daubentonii": ("ET", False), "myotis_dasycneme": ("ET", False),
    "myotis_pilosus": ("ET", False), "myotis_albescens": ("ET", True),
    "myotis_leibii": ("EA", False), "myotis_californicus": ("EA", False),
    "myotis_volans": ("EA", False), "myotis_lucifugus": ("EA", True),
    "myotis_velifer": ("EA", True), "myotis_siligorensis": ("EA", True),
    "myotis_muricola": ("EA", True), "myotis_welwitschii": ("EA", True),
    "myotis_bocagii": ("EA", True),
}

LEVEL = {"OA": "open", "EA": "edge", "ET": "edge", "NF": "narrow", "NG": "narrow", "PG": "plant"}


def assign(species, genus):
    code, unc = MYOTIS.get(species) or GENUS[genus]
    return code, LEVEL[code], unc
