"""Recover actual intervening branch lengths for event jumps and Pagel kappa."""
from argparse import ArgumentParser
from hashlib import sha256
from io import StringIO
from pathlib import Path
import re
from zipfile import ZipFile
import numpy as np
from Bio import Phylo
from evolution import BASE,OUT


def main(repo,archive):
    t=np.load(repo/BASE/"node_ages.npz");names=list(t["names"]);ix={n:i for i,n in enumerate(names)}
    with ZipFile(archive) as z:raw=z.read("Data/Phylogenies/Complete_phylogeny.nex")
    assert sha256(raw).hexdigest()=="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
    txt=raw.decode("utf-8-sig")
    labels={k:n.lower() for k,n in re.findall(r"^\s*(\d+)\s+([A-Za-z_]+),?\s*$",txt.split("TRANSLATE",1)[1].split(";",1)[0],re.M)}
    labels={k:("perimyotis_subflavus" if s=="pipistrellus_subflavus" else s) for k,s in labels.items()}
    trees=[l.split("=",1)[1].strip().removeprefix("[&R]").strip() for l in txt.splitlines() if l.lstrip().upper().startswith("TREE ")]
    out={};err=0.
    for j,idx in enumerate(t["draw_indices"]):
        tr=Phylo.read(StringIO(trees[idx]),"newick")
        edges=[];length=[]
        def visit(node):
            tips=[ix[labels[node.name]]] if node.is_terminal() and labels[node.name] in ix else []
            for child in node.clades:
                cs=visit(child)
                if 0<len(cs)<len(names):
                    col=np.zeros(len(names),np.uint8);col[cs]=1
                    edges.append(col);length.append(child.branch_length)
                tips.extend(cs)
            return tips
        assert len(visit(tr.root))==len(names)
        B=np.stack(edges,axis=1);l=np.array(length)
        assert l.min()>=0
        co=(B*l)@B.T
        rebuilt=np.median(np.diag(co))-co;np.fill_diagonal(rebuilt,0)
        err=max(err,np.abs(rebuilt-t["ages_ma"][j]).max())
        np.testing.assert_allclose(rebuilt,t["ages_ma"][j],atol=1e-7)
        out["edge"+str(j)]=B;out["length"+str(j)]=l
    np.savez_compressed(OUT/"tree_paths.npz",**out)
    print("20 full-tree path reconstructions; MRCA max error",err)

if __name__=="__main__":
    p=ArgumentParser();p.add_argument("repo",type=Path);p.add_argument("archive",type=Path)
    a=p.parse_args();main(a.repo,a.archive)
