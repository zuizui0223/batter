"""Extract Brownian species correlations from 20 fixed PHYLACINE posterior trees."""
from hashlib import sha256
from io import StringIO
from pathlib import Path
import re
import sys
from zipfile import ZipFile

from Bio import Phylo
import numpy as np
import pandas as pd

out=Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else Path(__file__).resolve().parent
with ZipFile(sys.argv[1]) as archive:
    raw=archive.read("Data/Phylogenies/Complete_phylogeny.nex")
assert sha256(raw).hexdigest()=="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
s=raw.decode("utf-8-sig")
mapping = dict(re.findall(r"^\s*(\d+)\s+([A-Za-z_]+)[,;]?\s*$", s.split("TRANSLATE",1)[1].split(";",1)[0],re.M))
assert len(mapping)==5831
# The USFWS tricolored bat species status assessment documents the genus change.
assert "Perimyotis_subflavus" not in mapping.values()
for key, name in mapping.items():
    if name == "Pipistrellus_subflavus":
        mapping[key] = "Perimyotis_subflavus"
wanted=set(pd.read_csv(out/"traits.csv").species)
names=sorted(wanted & {name.lower() for name in mapping.values()})
index={name:i for i,name in enumerate(names)}
trees=[line.split("=",1)[1].strip().removeprefix("[&R]").strip() for line in s.splitlines() if re.match(r"\s*TREE\s",line,re.I)]
assert len(trees)==1000
matrices=[]
for j in range(25,1000,50):
    tree=Phylo.read(StringIO(trees[j]),"newick")
    matrix=np.zeros((len(names),len(names)))
    def visit(node):
        if node.is_terminal():
            name=mapping[node.name].lower()
            tips=[index[name]] if name in index else []
        else:
            tips=[i for child in node.clades for i in visit(child)]
        if tips and node.branch_length is not None:
            matrix[np.ix_(tips,tips)]+=node.branch_length
        return tips
    assert sorted(visit(tree.root))==list(range(len(names)))
    depth=np.diag(matrix); assert depth.min()>40 and np.ptp(depth)<0.05
    matrices.append(matrix/np.sqrt(np.outer(depth,depth)))
k=np.mean(matrices,axis=0)
assert np.linalg.eigvalsh(k).min()>0
np.savez_compressed(out/"phylogeny.npz",names=names,cov=k)
print("matched tips",len(names))
