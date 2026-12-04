"""Dated node ages for field taxa on the same 20 PHYLACINE draws used in the two-layer SDM."""
from argparse import ArgumentParser
from hashlib import sha256
from io import StringIO
from pathlib import Path
import re
from zipfile import ZipFile

from Bio import Phylo
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "resource_climate_layers"


def extract(work, species=None, output=None):
    with ZipFile(work / "phylacine_release.zip") as z:
        raw = z.read("Data/Phylogenies/Complete_phylogeny.nex")
    assert sha256(raw).hexdigest() == "85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
    text = raw.decode("utf-8-sig")
    table = text.split("TRANSLATE", 1)[1].split(";", 1)[0]
    labels = {k:v.lower() for k,v in re.findall(r"^\s*(\d+)\s+([A-Za-z_]+),?\s*$",table,re.M)}
    labels = {k: ("perimyotis_subflavus" if v == "pipistrellus_subflavus" else v) for k,v in labels.items()}
    if species is None:
        species = pd.read_csv(BASE/"field.csv").species
    names = sorted(set(species) & set(labels.values()))
    index = {s:i for i,s in enumerate(names)}
    trees = [line.split("=",1)[1].strip().removeprefix("[&R]").strip() for line in text.splitlines()
             if line.lstrip().upper().startswith("TREE ")]
    draws = np.arange(25,1000,50)
    matrices = []
    for j in draws:
        tree = Phylo.read(StringIO(trees[j]),"newick")
        depths = tree.depths()
        height = {node: depths[node] for node in tree.get_terminals() if labels[node.name] in index}
        assert np.ptp(list(height.values())) < .01
        tip_depth = np.median(list(height.values()))
        ages = np.full((len(names),len(names)), np.nan)
        np.fill_diagonal(ages,0)
        def visit(node):
            if node.is_terminal():
                name = labels[node.name]
                return [index[name]] if name in index else []
            left = []
            for child in node.clades:
                right = visit(child)
                if left and right:
                    ages[np.ix_(left,right)] = tip_depth - depths[node]
                    ages[np.ix_(right,left)] = tip_depth - depths[node]
                left.extend(right)
            return left
        assert sorted(visit(tree.root)) == list(range(len(names)))
        assert np.isfinite(ages).all() and np.allclose(ages, ages.T) and ages.min() == 0
        matrices.append(ages)
    np.savez_compressed(output or HERE/"field_node_ages.npz", names=names, draw_indices=draws, ages_ma=matrices)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("work", type=Path)
    extract(ap.parse_args().work)
