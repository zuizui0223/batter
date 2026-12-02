"""Outcome-blind competitor-context support audit. No ecological slope fitted."""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EU = HERE.parent / "eu"
# Source: da7195d.../prospective/macro_community_fd/wing_call_transfer/outputs/
# guild_pgls_108/species_guilds.csv, blob 360e63c7d33a3a46ab4eaeae04ab6cd3f3d43195
# Exact labels of unflagged species in matched roster. V. murinus uncertain;
# M. mystacinus absent; neither used for partner selection.
GUILDS = {
    "Eptesicus serotinus": ("EA", "edge"),
    "Myotis daubentonii": ("ET", "edge"),
    "Myotis emarginatus": ("NG", "narrow"),
    "Myotis myotis": ("NG", "narrow"),
    "Myotis nattereri": ("NG", "narrow"),
    "Nyctalus leisleri": ("OA", "open"),
    "Nyctalus noctula": ("OA", "open"),
    "Pipistrellus kuhlii": ("EA", "edge"),
    "Pipistrellus nathusii": ("EA", "edge"),
    "Plecotus auritus": ("NG", "narrow"),
    "Rhinolophus ferrumequinum": ("NF", "narrow"),
    "Rhinolophus hipposideros": ("NF", "narrow"),
}


def restore():
    source = EU / "src/gedi_strict_source_block_v1.py"
    marker = 'names=["neutral","TLG","TLG+R50","TLG+PAVD","TLG+R50+PAVD"]'
    contents = source.read_text()
    assert contents.count(marker) == 1
    ns = {"__file__": str(source)}
    cwd = os.getcwd()
    os.chdir(EU / "data")
    try:
        exec(compile(contents.split(marker)[0], str(source), "exec"), ns)
    finally:
        os.chdir(cwd)
    return ns


def candidates(roster):
    t = pd.read_csv(HERE.parent / "traits/traits.csv", dtype={"species_key": str})
    c = pd.read_csv(HERE.parent / "sensory_wing/free_flight.csv")
    t = t.merge(c, on="species", validate="one_to_one").set_index("species_key").loc[roster]
    z = np.log(t[["AR", "WL", "peak_khz", "duration_ms"]].to_numpy(float))
    assert np.isfinite(z).all() and np.all(z.std(0) > 0)
    z = (z - z.mean(0)) / z.std(0)
    names = t.species.to_dict()
    out = []
    for level, label in enumerate(("detailed", "broad")):
        for i, s in enumerate(roster):
            if names[s] not in GUILDS:
                continue
            other = [j for j, v in enumerate(roster) if j != i and names[v] in GUILDS
                     and GUILDS[names[v]][level] == GUILDS[names[s]][level]]
            if not other:
                continue
            j = min(other, key=lambda k: (np.linalg.norm(z[i] - z[k]), roster[k]))
            out.append((label, s, roster[j], float(np.linalg.norm(z[i] - z[j]))))
    a, b = [t.index[t.species.eq(n)][0] for n in ("Plecotus auritus", "Rhinolophus ferrumequinum")]
    dist = float(np.linalg.norm(z[roster.index(a)] - z[roster.index(b)]))
    out.extend([("posthoc_focal", a, b, dist), ("posthoc_focal", b, a, dist)])
    return names, out


def group_keys(ns):
    """Reconstruct metadata without altering the original randomized sampler."""
    meta = []
    for key, part in ns["f"].groupby(ns["G"], sort=True):
        by = {s: np.sort(v.cell_index.unique()) for s, v in part.groupby("species_key", sort=True)}
        for s, t in itertools.combinations(sorted(by), 2):
            a, b = by[s], by[t]
            if len(a) == len(b) == 1 and a[0] == b[0]:
                continue
            meta.append((str(key[0]), str(key[1]), int(key[2]), int(key[3]), s, t))
    gi = ns["gi"]
    assert len(meta) == len(ns["gb"]) == len(ns["gs"]) == 1626
    roster = ns["roster"]
    for g, (p, y, bx, by, s, t) in enumerate(meta):
        assert (bx, by) == ns["gb"][g] and p == ns["gs"][g]
        ix = np.flatnonzero(gi == g)
        assert len(ix) and np.all(ns["sa"][ix] == roster.index(s))
        assert np.all(ns["sb"][ix] == roster.index(t))
    return meta


def main(out):
    ns = restore()
    roster, gi, ca, cb = [ns[k] for k in ("roster", "gi", "ca", "cb")]
    valid = ns["valid"].to_numpy(bool)
    mask = ns["mask"]
    assert (int(mask.sum()), len(np.unique(ns["block"][mask])),
            len(np.unique(ns["src"][mask])), len(roster)) == (28284, 48, 36, 14)
    meta = group_keys(ns)
    names, cand = candidates(roster)
    f = ns["f"].copy()
    providers = sorted(f.dataset_key.unique(), key=lambda p: hashlib.sha256(p.encode()).hexdigest())
    halves = {p: j % 2 for j, p in enumerate(providers)}
    f = f.loc[valid[f.cell_index.to_numpy(int)]].copy()
    f["half"] = f.dataset_key.map(halves)
    exposure = {}
    for key, d in f.groupby(["bx", "by", "year", "half"], sort=False):
        x, y, year, half = key
        exposure[(int(x), int(y), str(year), int(half))] = (
            d.dataset_key.nunique(), d.cell_index.nunique(), set(d.species_key))
    groups = {}
    for g in np.unique(gi[mask]):
        rows = np.flatnonzero(mask & (gi == g))
        groups[int(g)] = (len(rows), np.unique(np.r_[ca[rows], cb[rows]]))
    r50 = ns["ct"]["R50"].to_numpy(float)
    summary = []
    for kind, focal, competitor, distance in cand:
        strata = {}
        for g, (n, cells) in groups.items():
            provider, year, bx, by, s, t = meta[g]
            if focal not in (s, t):
                continue
            anchor = t if s == focal else s
            if anchor == competitor:
                continue
            half = halves[provider]
            npv, nc, taxa = exposure.get((bx, by, year, 1-half), (0, 0, set()))
            if npv < 2 or nc < 10 or len(taxa - {focal, anchor, competitor}) < 3:
                continue
            c = int(competitor in taxa)
            strata.setdefault((bx, by, provider, anchor), []).append(
                (c, n, cells, year, half))
        both = {k:v for k,v in strata.items() if {i[0] for i in v} == {0,1}}
        counts = {}
        for c in (0,1):
            records = [(k,row) for k, v in both.items() for row in v if row[0] == c]
            endpoints = np.unique(np.concatenate([r[2] for k,r in records])) if records else np.array([], dtype=int)
            counts[str(c)] = {
                "groups": len(records),
                "comparisons": sum(int(r[1]) for k,r in records),
                "blocks": len({k[:2] for k,r in records}),
                "providers": len({k[2] for k,r in records}),
                "anchors": len({k[3] for k,r in records}),
                "years": len({r[3] for k,r in records}),
                "provider_halves": sorted({r[4] for k,r in records}),
                "endpoint_cells": len(endpoints),
                "r50_range": [float(r50[endpoints].min()), float(r50[endpoints].max())] if len(endpoints) else None
            }
        ranges = [v["r50_range"] for v in counts.values()]
        overlap = max(0., min(v[1] for v in ranges)-max(v[0] for v in ranges)) if all(v is not None for v in ranges) else 0.
        checks = {k: all(v[k]>=n for v in counts.values()) for k,n in
                  [("blocks",6),("providers",3),("anchors",2),("groups",20),("comparisons",100)]}
        checks["halves"] = all(v["provider_halves"]==[0,1] for v in counts.values())
        checks["r50_overlap"] = overlap > 0
        summary.append({
            "kind":kind, "focal":names[focal], "competitor":names[competitor],
            "focal_guild":GUILDS[names[focal]][0], "competitor_guild":GUILDS[names[competitor]][0],
            "trait_distance":distance, "effort_eligible_strata":len(strata), "matched_strata":len(both),
            "state_counts":counts, "common_r50_range_width":overlap,
            "checks":checks, "admitted":all(checks.values())
        })
    admitted = [r for r in summary if r["kind"]=="detailed" and r["admitted"]]
    n = len({r["focal"] for r in admitted})
    genera = len({r["focal"].split()[0] for r in admitted})
    gate = n >= 5 and genera >= 3
    result = {"status":"A1_SUPPORT_READY" if gate else "STOP_INSUFFICIENT_COMPETITOR_CONTEXT_SUPPORT",
              "source_comparisons":int(mask.sum()),"source_blocks":48,"source_providers":36,
              "exposure_provider_halves":[sum(v==h for v in halves.values()) for h in (0,1)],
              "n_primary_admitted_focal":n,"n_primary_admitted_genera":genera,"candidates":summary,
              "slope_fits":0,"interpretation":"C0 denotes not recorded by opposite provider half, not absence"}
    out.mkdir(parents=True,exist_ok=True)
    (out/"support.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="candidates"},indent=2),flush=True)
    for row in summary:
        print(row["kind"],row["focal"],row["competitor"],row["matched_strata"],row["admitted"],flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args().out)
