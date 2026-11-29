"""Extract exact-roster Brownian matrices for the 20 posterior samples used in BATTER V10."""
import argparse
import hashlib
import io
import json
import re
import shutil
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
from Bio import Phylo


URL = "https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip"
ZIP_HASH = "6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
MEMBER = "Data/Phylogenies/Complete_phylogeny.nex"
MEMBER_HASH = "85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
INDICES = list(range(25, 1000, 50))


def selected_trees(blob):
    statements = blob.decode("utf-8-sig").split(";")
    translation = [s for s in statements if re.match(r"\s*translate\b", s, re.I)]
    records = [s for s in statements if re.match(r"\s*(?:tree|utree)\s+", s, re.I)]
    assert len(records) == 1000 and len(translation) == 1
    subset = "#NEXUS\nBegin trees;\n" + translation[0] + ";\n"
    subset += ";\n".join(records[i] for i in INDICES) + ";\nEnd;\n"
    return Phylo.parse(io.StringIO(subset), "nexus")


def extract(tree, names):
    tip_map = {}
    for tip in tree.get_terminals():
        label = " ".join(tip.name.strip("'\"").replace("_", " ").split())
        if label in names:
            assert label not in tip_map
            tip_map[label] = tip
    assert set(tip_map) == set(names), sorted(set(names) - set(tip_map))
    depth = tree.depths()
    # Retain paths once per focal tip; no Newick pruning or branch rounding.
    paths = [[tree.root] + tree.get_path(tip_map[name]) for name in names]
    shared = np.empty((len(names), len(names)))
    for i, path in enumerate(paths):
        for j in range(i + 1):
            common = tree.root
            for x, y in zip(path, paths[j]):
                if x is not y:
                    break
                common = x
            shared[i, j] = shared[j, i] = depth[common]
    assert np.ptp(np.diag(shared)) <= 0.05
    root = float(shared.min())
    focal = shared - root
    scale = np.sqrt(np.diag(focal))
    corr = focal / np.outer(scale, scale)
    assert np.all(np.isfinite(corr)) and np.allclose(np.diag(corr), 1)
    assert np.linalg.eigvalsh(corr).min() > 0
    return corr, focal, shared, [tip_map[name].name for name in names]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--inventory", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--zip", type=Path)
    args = p.parse_args()
    inventory = json.loads(args.inventory.read_text())
    names = list(dict.fromkeys(row["taxon"] for row in inventory["rows"] if row["source"] == "Europe_GBIF"))
    assert len(names) == 14
    tiny = Phylo.read(io.StringIO("(((A:1,B:1):1,C:2):3,D:5);"), "newick")
    corr, _, _, _ = extract(tiny, ["A", "B", "C"])
    assert np.allclose(corr, [[1,.5,0],[.5,1,0],[0,0,1]])
    with tempfile.TemporaryDirectory() as tmp:
        archive = args.zip or Path(tmp) / "phylacine.zip"
        if args.zip is None:
            request = urllib.request.Request(URL, headers={"User-Agent": "BATTER-PHYLACINE-reproducible-analysis"})
            with urllib.request.urlopen(request, timeout=180) as response, archive.open("wb") as handle:
                shutil.copyfileobj(response, handle, length=1024*1024)
        with archive.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        assert archive.stat().st_size == 106362537 and digest == ZIP_HASH
        with zipfile.ZipFile(archive) as bundle:
            content = bundle.read(MEMBER)
        assert len(content) == 132041786 and hashlib.sha256(content).hexdigest() == MEMBER_HASH
        results = [extract(tree, names) for tree in selected_trees(content)]
    assert len(results) == 20 and all(r[3] == results[0][3] for r in results)
    corr = np.asarray([r[0] for r in results])
    focal = np.asarray([r[1] for r in results])
    whole = np.asarray([r[2] for r in results])
    args.out.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(args.out / "phylo_covariance.npz", species=names, tree_indices=INDICES,
                        matrices=corr, mean=corr.mean(axis=0), shared_focal_ma=focal, shared_full_ma=whole)
    receipt = {"release_url":URL,"release_sha256":ZIP_HASH,"member":MEMBER,
               "member_sha256":MEMBER_HASH,"indices_zero_based":INDICES,"species":names,
               "input_species_inventory_sha256":hashlib.sha256(args.inventory.read_bytes()).hexdigest(),
               "matched_source_tips":results[0][3],"posterior_draws":len(results),
               "focal_crown_age_ma":[float(x.diagonal().mean()) for x in focal],
               "minimum_corr_eigenvalue":[float(np.linalg.eigvalsh(x)[0]) for x in corr],
               "correlation_definition":"Brownian shared branch length since MRCA of 14 tips divided by geometric mean of root-to-tip lengths; each diagonal is one. Full mammal-root shared length also supplied.",
               "array_sha256":hashlib.sha256((args.out / "phylo_covariance.npz").read_bytes()).hexdigest()}
    (args.out / "phylo_provenance.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
