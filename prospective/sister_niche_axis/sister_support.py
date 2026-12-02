"""Stage 1 only. No trait-distance outcomes are fitted.
Usage: python sister_support.py --archive PHYLACINE_1.2.1.zip
    --traits macro_fd_v55b_predictions.csv --out support
Current native range rasters are read directly from the verified release ZIP.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import hashlib
import io
import json
from pathlib import Path
import re
import zipfile

from Bio import Phylo
import numpy as np
import pandas as pd
from rasterio.io import MemoryFile
from pyproj import CRS, Transformer

TREE_IDS = tuple(range(25, 1000, 50))
ARCHIVE_HASH = "6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
TREE_HASH = "85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
TRAIT_HASH = "f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf"

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda: f.read(2**20), b''):
            h.update(chunk)
    return h.hexdigest()

def strict_cherries(tree, translation, roster):
    for node in tree.find_clades(order="preorder"):
        if len(node.clades) != 2 or not all(c.is_terminal() for c in node.clades):
            continue
        a,b = sorted(translation[c.name] for c in node.clades)
        if a not in roster or b not in roster:
            continue
        la,lb = (float(c.branch_length) for c in node.clades)
        if min(la,lb) < 0 or not np.isclose(la,lb,rtol=1e-4,atol=1e-5):
            raise ValueError(f"Non-ultrametric cherry {a}, {b}: {la}, {lb}")
        yield a,b,(la+lb)/2

def overlap(a,b):
    na,nb = int(a.sum()),int(b.sum())
    if min(na,nb)==0:
        raise ValueError("Zero map is not allopatry")
    n = int(np.count_nonzero(a&b))
    return na,nb,n,n/min(na,nb),n/(na+nb-n)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--traits",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    archive_hash=sha(args.archive)
    assert archive_hash==ARCHIVE_HASH, "PHYLACINE release snapshot mismatch"
    assert sha(args.traits)==TRAIT_HASH, "Trait snapshot mismatch"
    t=pd.read_csv(args.traits).query("design=='primary24' and cohort=='full'")
    fields=["family","log_BM","log_AR","log_WL","log_PF","log_duration","log_band"]
    assert t.groupby("species")[fields].nunique(dropna=False).max().max()==1
    t=t.drop_duplicates("species").set_index("species")
    assert len(t)==122 and t[fields].notna().all().all()
    with zipfile.ZipFile(args.archive) as archive:
        members=[n for n in archive.namelist() if n.endswith("/Complete_phylogeny.nex")]
        assert len(members)==1
        raw=archive.read(members[0])
    assert hashlib.sha256(raw).hexdigest()==TREE_HASH
    s=raw.decode("utf-8-sig")
    trans=re.search(r"\btranslate\s+(.*?);",s,re.I|re.S).group(1)
    translation={k:v.strip("'\"").lower() for k,v in (x.strip().split(maxsplit=1) for x in trans.strip().split(","))}
    trees=re.findall(r"^\s*(?:tree|utree)\s+[^=]+=([^;]+);",s,re.M|re.I)
    assert len(trees)==1000 and len(set(translation.values()))==len(translation)
    ages=defaultdict(list); per_tree=[]
    for i in TREE_IDS:
        tree=Phylo.read(io.StringIO(trees[i].strip()+";"),"newick")
        assert set(c.name for c in tree.get_terminals())==set(translation)
        candidates=[]
        for a,b,age in strict_cherries(tree,translation,t.index):
            if a in t.index and b in t.index:
                ages[a,b].append((i,age)); candidates.append((a,b))
                per_tree.append([i,a,b,age])
        assert len({x for pair in candidates for x in pair})==2*len(candidates)
    pd.DataFrame(per_tree,columns=["tree","a","b","age_ma"]).to_csv(args.out/"per_tree.csv",index=False)
    consensus={k:v for k,v in ages.items() if len(v)>=16}
    assert len({x for pair in consensus for x in pair})==2*len(consensus)
    pd.DataFrame([[a,b,len(v),float(np.median([x[1] for x in v]))] for (a,b),v in sorted(consensus.items())],columns=['a','b','n_trees','median_age_ma']).to_csv(args.out/'tree_consensus.csv',index=False)
    print(json.dumps({'stage':'tree_support','n_consensus_pairs':len(consensus),'n_roster':len(t),'max_possible_pairs':len(t)//2}),flush=True)
    archive=zipfile.ZipFile(args.archive)
    paths=defaultdict(list)
    for member in archive.namelist():
        parts=Path(member).parts
        if "Current" in parts and Path(member).suffix.lower()==".tif":
            paths[Path(member).stem.lower()].append(member)
    assert len(paths)>=5000, "Incomplete current range archive"
    expected=CRS.from_proj4("+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")
    project=Transformer.from_crs("EPSG:4326",expected,always_xy=True)
    west,south=project.transform(-180,-60)
    east,north=project.transform(180,90)
    geometry=[]; map_hashes={}
    @lru_cache(None)
    def read(sp):
        if len(paths[sp])!=1:
            return None,"missing_or_ambiguous_raster"
        member=paths[sp][0]
        raw=archive.read(member)
        with MemoryFile(raw) as mem, mem.open() as src:
            if src.crs is None or not CRS.from_wkt(src.crs.to_wkt()).equals(expected,ignore_axis_order=True):
                raise ValueError(f"Native Behrmann CRS not confirmed for {sp}: {src.crs}")
            g=(src.shape,tuple(src.transform),src.crs.to_wkt())
            if geometry and geometry[0]!=g: raise ValueError("Native grids differ")
            if not geometry: geometry.append(g)
            if not (96000<=abs(src.transform.a)<=97000 and 96000<=abs(src.transform.e)<=97000):
                raise ValueError("Not native ~96.5-km PHYLACINE grid")
            if abs(src.transform.b)>1e-8 or abs(src.transform.d)>1e-8:
                raise ValueError("Unexpected rotated native grid")
            b=src.bounds
            if max(abs(b.left-west),abs(b.right-east),abs(b.top-north),abs(b.bottom-south))>2*97000:
                raise ValueError(f"Not complete global native extent: {b}")
            a=src.read(1,masked=True)
            if not np.isin(a.compressed(),[0,1]).all(): raise ValueError("Nonbinary map")
            present=np.asarray(a.filled(0)==1)
        map_hashes[sp]={"member":member,"sha256":hashlib.sha256(raw).hexdigest()}
        if not present.any(): return None,"zero_map"
        return present,"ok"
    rows=[]
    for (a,b),v in sorted(consensus.items()):
        aa,sa=read(a); bb,sb=read(b)
        x=[a,b,t.at[a,"family"],t.at[b,"family"],len(v),np.median([z[1] for z in v]),min(z[1] for z in v),max(z[1] for z in v),sa,sb]
        if aa is not None and bb is not None:
            x.extend(overlap(aa,bb))
        else: x.extend([np.nan]*5)
        rows.append(x)
    cols=["a","b","family_a","family_b","n_trees","age_median","age_min","age_max","map_a","map_b","area_cells_a","area_cells_b","intersection","overlap_min","jaccard"]
    df=pd.DataFrame(rows,columns=cols)
    df.to_csv(args.out/"consensus_support.csv",index=False)
    valid=df.dropna(subset=["overlap_min"])
    fam=valid[valid.family_a==valid.family_b]
    varying=int((fam.groupby("family_a").overlap_min.nunique()>1).sum())
    stats={"n_roster":len(t),"n_roster_in_full_tree":int(t.index.isin(translation.values()).sum()),
           "consensus_pairs":len(df),"mapped_pairs":len(valid),"zero":int(valid.overlap_min.eq(0).sum()),
           "positive":int(valid.overlap_min.gt(0).sum()),"substantial":int(valid.overlap_min.ge(.2).sum()),
           "families":len(set(valid.family_a)|set(valid.family_b)),"varying_families":varying}
    archive.close()
    stats["preliminary_gate"]=bool(stats["mapped_pairs"]>=30 and min(stats["zero"],stats["positive"])>=10 and stats["families"]>=5 and varying>=4)
    receipt={"status":"support_only_no_trait_outcomes","statistics":stats,"archive_sha256":archive_hash,
             "tree_sha256":TREE_HASH,"traits_sha256":TRAIT_HASH,"ranges":map_hashes,"grid":geometry,
             "limitation":"Release SHA256, native CRS, global extent and raster hashes checked; climate, power and model-rank gates remain before fitting."}
    (args.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(stats,indent=2))

if __name__=="__main__":
    main()
