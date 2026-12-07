"""Retain exact mapped tips from 20 fixed PHYLACINE complete posterior trees."""
from hashlib import sha256
from io import StringIO
from pathlib import Path
import re
from zipfile import ZipFile

from Bio import Phylo
import numpy as np
import pandas as pd
import requests


URL = "https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip"
NEXUS = "Data/Phylogenies/Complete_phylogeny.nex"
DIGEST = "85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"


def integrate(db, src, path):
    if path is None:
        path = src.cache / "phylacine_release.zip"
    if not path.exists():
        response=requests.get(URL,timeout=180)
        response.raise_for_status()
        path.write_bytes(response.content)
    with ZipFile(path) as z:
        raw=z.read(NEXUS)
    if sha256(raw).hexdigest()!=DIGEST:
        raise ValueError("Complete phylogeny source mismatch")
    src.record(NEXUS,URL,raw)
    data=raw.decode("utf-8-sig")
    mapping=dict(re.findall(r"^\s*(\d+)\s+([A-Za-z_]+)[,;]?\s*$",data.split("TRANSLATE",1)[1].split(";",1)[0],re.M))
    seq=[line.split("=",1)[1].strip().removeprefix("[&R]").strip() for line in data.splitlines() if re.match(r"\s*TREE\s",line,re.I)]
    assert len(mapping)==5831 and len(seq)==1000
    catalog=pd.read_sql("SELECT taxon_id,species FROM map_species ORDER BY taxon_id",db)
    taxa=catalog[catalog.species.isin({s.lower() for s in mapping.values()})]
    index={s:i for i,s in enumerate(taxa.species)}
    source_to_id={k:index[v.lower()] for k,v in mapping.items() if v.lower() in index}
    ids=taxa.taxon_id.to_numpy()
    n=len(ids)
    corr=np.zeros((n,n))
    distance=np.zeros_like(corr)
    picks=range(25,1000,50)
    for draw in picks:
        tree=Phylo.read(StringIO(seq[draw]),"newick")
        common=np.full((n,n),np.nan)
        depths=np.full(n,np.nan)

        def visit(node,depth):
            depth+=node.branch_length or 0.
            if node.is_terminal():
                tip=source_to_id.get(node.name)
                if tip is None:
                    return []
                depths[tip]=depth
                return [tip]
            collected=[]
            for child in node.clades:
                child_tips=visit(child,depth)
                if collected and child_tips:
                    common[np.ix_(collected,child_tips)]=depth
                    common[np.ix_(child_tips,collected)]=depth
                collected.extend(child_tips)
            return collected

        recovered=visit(tree.root,0.)
        assert sorted(recovered)==list(range(n))
        np.fill_diagonal(common,depths)
        assert np.isfinite(common).all()
        distance+=depths[:,None]+depths[None,:]-2*common
        crown=common.min()
        height=depths-crown
        assert height.min()>0
        corr+=(common-crown)/np.sqrt(np.outer(height,height))
    a,b=np.triu_indices(n)
    corr/=len(picks)
    distance/=len(picks)
    assert np.allclose(np.diag(corr),1) and np.allclose(np.diag(distance),0)
    db.execute("""CREATE TABLE map_phylo(taxon_a INTEGER REFERENCES map_species(taxon_id),
            taxon_b INTEGER REFERENCES map_species(taxon_id),mean_path_ma REAL NOT NULL,
            bm_correlation REAL NOT NULL, PRIMARY KEY(taxon_a,taxon_b)) WITHOUT ROWID""")
    db.executemany("INSERT INTO map_phylo VALUES(?,?,?,?)",
                   zip(ids[a].tolist(),ids[b].tolist(),distance[a,b].tolist(),corr[a,b].tolist()))
