"""Independent scalar replay. Optional argument: directory of archived original JPEGs."""
import csv
import hashlib
import itertools
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2] / "prospective/macro_community_fd/wing_call_transfer"
PANEL = BASE / "functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv"
IMAGES = {
    "figure_003":"3870e93c3b54e6b0b54b523656cbba0438710b00601b6225a2816b6428bcd517",
    "figure_004":"0c3f61ef16cf5ff39a6a60ae4058d2a4d95620260d6ad3957039c5caac8251e5",
    "table_001":"144b49334addb653883164db90db4364fe31b0a08f145b64b7ef9f67e13fc4de",
    "table_002":"25620737e166a9ee7a75ba8a80a005fc7eb4f706860c3367138e9831af61ce37",
}


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def photo_check(source, heights):
    import cv2
    for key, want in IMAGES.items():
        path = source / ("batter_rex_" + key + ".jpg")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == want, key
    axes = {("La_Selva","wet"):("003",85.8,52.05,530,30.98),
            ("La_Selva","dry"):("003",1144,57.14,534,31.95),
            ("Tiputini","wet"):("004",27,50.42,481.5,30.23),
            ("Tiputini","dry"):("004",1129.5,40.45,481.5,30.23)}
    for (forest, season), (fig,y0,step,x0,scale) in axes.items():
        image = cv2.imread(str(source / ("batter_rex_figure_" + fig + ".jpg")), 0)
        _,_,stats,centers = cv2.connectedComponentsWithStats((image < 105).astype("uint8"))
        eligible = [(x,y,area) for (_,_,w,h,area),(x,y) in zip(stats,centers)
                    if 19 <= w <= 34 and 20 <= h <= 29 and x>x0]
        checked, errors = defaultdict(int), []
        for i,r in enumerate(v for v in heights if (v["forest"],v["season"])==(forest,season)):
            if r["food_m"] == "NA" or abs(float(r["food_m"])-float(r["capture_m"])) < 1.5:
                continue
            for endpoint, lo, hi in [("food_m",370,600),("capture_m",95,235)]:
                xs = [x for x,y,a in eligible if abs(y-(y0+i*step))<10 and lo<a<hi]
                if not xs:
                    continue
                delta = min(abs((x-x0)/scale-float(r[endpoint])) for x in xs)
                # Legend markers in lower right can be extra candidates.
                if delta > 1 and len(xs)==1 and fig=="003" and season=="dry" and i>=15:
                    continue
                errors.append((delta,r["species"],endpoint))
                checked[endpoint] += 1
        assert min(checked.values()) >= 8 and max(errors)[0] < .55, (forest,season,max(errors))
        print(f"{forest} {season}: {dict(checked)}, max centre discrepancy {max(errors)[0]:.3f} m")


def replay(heights):
    field = defaultdict(dict)
    for r in read(PANEL):
        if r["method"]!="capture" or r["forest"] in {"Makiling","Palanan"}:
            continue
        assert r["forest"] not in {"Tiputini","La_Selva"}
        if not all(r[k] for k in ("high","low","effort_ratio")):
            continue
        hi,lo = map(float,(r["high"],r["low"]))
        eff = float(r["effort_ratio"])
        if hi+lo<5 or eff<=0:
            continue
        scale=min(1,30/(hi+lo))
        value = math.log((hi*scale+.5)/((lo*scale+.5)*eff))
        field[r["forest"],r["condition"]][r["species"]] = value
    bypanel = defaultdict(dict)
    for r in heights:
        if r["food_m"]!="NA":
            bypanel[r["forest"],r["season"]][r["species"]]=float(r["food_m"])
    recovered = {}
    bysite = defaultdict(lambda:defaultdict(list))
    for (site,season), measures in bypanel.items():
        for a,b in itertools.combinations(sorted(measures),2):
            donors = defaultdict(list)
            for (forest,_),g in field.items():
                if a in g and b in g:
                    donors[forest].append(g[b]-g[a])
            if len(donors)<3:
                continue
            pred = statistics.mean(statistics.mean(ds) for ds in donors.values())
            observed = measures[b]-measures[a]
            score = .5 if (abs(observed)<=1 or abs(pred)<1e-12) else float((observed>0)==(pred>0))
            recovered[site,season,a,b] = (pred,observed,score,sorted(donors))
            bysite[site][a,b].append(score)
    published = read(HERE/"pair_scores.csv")
    assert len(recovered)==len(published)
    for r in published:
        pred, obs, s, donors = recovered[r["forest"],r["season"],r["a"],r["b"]]
        assert math.isclose(pred,float(r["donor_delta"]),abs_tol=1e-8,rel_tol=1e-8)
        assert (obs,s,donors)==(float(r["food_delta"]),float(r["donor_credit"]),r["donors"].split("|"))
    means = {site:statistics.mean(map(statistics.mean,dyads.values())) for site,dyads in bysite.items()}
    means["both"] = statistics.mean(means.values())
    for r in read(HERE/"summary.csv"):
        if r["test"]=="primary":
            assert abs(means[r["forest"]]-float(r["agreement"]))<1e-8
    print(f"Reconstructed all {len(recovered)} scored pair-seasons, donor identities, signs and balanced means.")
    p = json.loads((HERE/"genus_null.json").read_text())
    assert math.isclose(means["both"],p["observed"])
    assert p["exact"] and p["configurations"]==p["draws"]==2


if __name__ == "__main__":
    heights = read(HERE/"external_heights.csv")
    replay(heights)
    if len(sys.argv)>1:
        photo_check(Path(sys.argv[1]), heights)
