"""Read-only audit of congener presence flags. Run Python 3.12 without packages.
Optional arguments: path to v42 with generated data, path to v13 frozen .zip[.b64].
Native records and name variants only veto a 'single' label, never enter outcomes.
"""
import base64
import csv
import hashlib
import io
import sqlite3
import sys
import zipfile
from collections import defaultdict
from itertools import combinations
from pathlib import Path

root = Path(__file__).resolve().parent.parent
base = Path(sys.argv[1]) if len(sys.argv) > 1 else root / ("v42" if (root / "v42").is_dir() else "v6")
archive = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64"
if len(sys.argv) <= 2 and not archive.is_file():
    archive = root / "inputs/vertical_congeners_v2/frozen.zip"
payload = archive.read_bytes()
if archive.suffix == ".b64":
    payload = base64.b64decode(payload)
assert hashlib.sha256(payload).hexdigest() == "41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2"
db = sqlite3.connect(":memory:")
with zipfile.ZipFile(io.BytesIO(payload)) as z:
    db.deserialize(z.read("BatVerticalDB_v0.9_design.sqlite"))
    assert z.read("pair_decisions_v09.csv") == (base/"data/pair_decisions_v09.csv").read_bytes()
db.execute("pragma query_only=on")


def read(relative):
    with (base / relative).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


matrix = defaultdict(lambda: defaultdict(set))
genera = defaultdict(set)
for row in read("data/capture.csv"):
    if row["use"] != "True":
        continue
    assert float(row["U"]) + float(row["L"]) >= 5
    matrix[row["sp"]][row["forest"]].add(row["panel"])
    genera[row["genus"]].add(row["sp"])
traits = {r["sp"] for r in read("data/digits.csv") if r["source_flag"] == "ok"}
sites = set.union(*(set(m) for m in matrix.values()))
assert len(sites) == 15 and len(matrix) == 82

# Independent inventory of binary counts, including rare records and acoustic records.
positive = defaultdict(set)
for key, site, n in db.execute("select taxon_key,landscape_id,count from binary_observations"):
    if site in sites and key and n > 0:
        positive[site].add(key)
assert {(site,key) for site in sites for key in positive[site]} == {
    (r["landscape_id"],r["taxon_key"]) for r in read("data/pair_decisions_v09.csv")
    if r["taxon_key"] and r["landscape_id"] in sites and float(r["count_total"]) > 0}

# Distinguish an overlapping representation (Amanã) from a separate, quarantined
# campaign (BDFFP). In the latter the discrepancy is in Artibeus cinereus.
native = defaultdict(set)
views = set()
for view,site,key,label,n in db.execute(
    "select view_id,landscape_id,taxon_key,taxon_original,count from native_observations where count>0"):
    if site not in sites:
        continue
    views.add(view)
    k = key or label.lower().replace("(koopmania) ", "").replace(" ", "_")
    native[site].add(k)
assert views == {"amana_capture_annex","profiles_Amana","bdffp_2020_cf","bdffp_2020_f"}
assert list(db.execute("select * from quarantine_silva_discrepancies")) == [("cf","artibeus_cinereus",29,28)]
for view,gate,add in db.execute("select view_id,analysis_gate,add_to_binary from representation_registry"):
    if view in views:
        assert add == 'false'
        assert gate == ('quarantine_margin_conflict' if view.startswith('bdffp') else 'alternative_representation')
assert list(db.execute("select view_id,panel_id,layer,count from native_observations "
                       "where landscape_id='Amana' and taxon_original='Sturnira lilium' and count>0")) == [
                           ('amana_capture_annex','varzea_wet','low',1)]
# No positive original labels are silently recoded in the analysis. Candidate IDs
# are used exclusively to veto a putative single record.
alias = defaultdict(set)
by_id = defaultdict(set)
for key,ident in db.execute("select taxon_key,candidate_id from taxonomy_candidate_links where candidate_id is not null"):
    by_id[ident].add(key)
for keys in by_id.values():
    for key in keys:
        alias[key].update(keys - {key})
for table,col in [('aux_francis','landscape'),('aux_andreozzi_composition','site'),
                  ('aux_whybird','site'),('aux_yurubi','site')]:
    assert not sites.intersection(r[0] for r in db.execute(f"select distinct {col} from {table}"))
db.close()


def audit(with_traits):
    candidates = []
    original = []
    mixed = []
    for genus in sorted(genera):
        keys = genera[genus] & traits if with_traits else genera[genus]
        for x,y in combinations(sorted(keys),2):
            m,n = matrix[x],matrix[y]
            common = m.keys() & n.keys()
            if not common:
                continue
            assert all(m[s] & n[s] for s in common)
            mixed.extend((x,y,s) for s in common if m[s] != n[s])
            a,b = m.keys()-n.keys(),n.keys()-m.keys()
            candidates.append((x,y,common,a,b))
            original.append([x,y,str(len(common)),str(len(a)),str(len(b)),
                             *['|'.join(sorted(t)) for t in (common,a,b)]])
    if with_traits:
        assert original == [list(r.values()) for r in read("results/displacement_eligibility.csv")]
    print("Wing" if with_traits else "All",len(candidates),"pairs,",
          sum(len(p[2]) for p in candidates),"joint pair-forests,",len(mixed),"panel imbalances")
    assert {s for x,y,s in mixed} == {"Madre_Selva"}
    out = []
    for stage in range(5):
        eligible = []
        veto = []
        single = directional = 0
        for x,y,common,a,b in candidates:
            retained = []
            for focal,other,rows in [(x,y,a),(y,x,b)]:
                ok = []
                for site in sorted(rows):
                    stop = 5
                    if other in positive[site]:
                        stop = 1
                    elif other in native[site]:
                        stop = 2 if site == "Amana" else 3
                    elif alias[other] & (native[site] | positive[site]):
                        stop = 4
                    if stage < stop:
                        ok.append(site)
                    elif stage == stop:
                        veto.append((focal,other,site))
                single += len(ok)
                directional += bool(ok)
                retained.append(len(ok))
            if min(retained) >= 1:
                eligible.append((x,y,len(common),*retained))
        summary = (single,directional,len(eligible),sum(p[2] for p in eligible),
                   sum(min(p[2:])>=2 for p in eligible))
        out.append(summary)
        print(stage,summary)
        if stage>=2:
            for line in veto:
                print("veto",*line)
    print("retained",eligible)
    return out


print("Stage 0 threshold, 1 all binary positives, 2 +Amana, 3 +BDFFP, 4 +name candidates")
print("Columns: single instances, directional comparisons, eligible pairs, eligible joint instances, each class>=2")
wing = audit(True)
assert wing == [(57,19,7,13,0),(45,16,4,5,0),(45,16,4,5,0),(40,14,3,3,0),(38,14,3,3,0)]
result = audit(False)
assert result == [(221,53,14,28,2),(199,49,10,19,0),(198,48,9,16,0),(189,45,8,14,0),(183,44,7,12,0)]
print("PASS: binary, native, quarantine and alias exclusions verified.")
