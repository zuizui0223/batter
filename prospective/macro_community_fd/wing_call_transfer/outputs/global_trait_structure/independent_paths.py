"""Bounds over every maximum set of edge-disjoint open/narrow comparisons."""
import hashlib
import io
import itertools
import re
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.linalg import solve_triangular
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

out = Path(__file__).resolve().parent
work = out.parents[1] / "work"
guild_file = "prospective/macro_community_fd/wing_call_transfer/outputs/guild_pgls_108/species_guilds.csv"
raw = subprocess.check_output(["git", "-C", str(work / "batter-macro-sync"), "show", "5f24daa:" + guild_file])
guild = pd.read_csv(io.BytesIO(raw)).set_index("species").query("level in ['open','edge','narrow']")
assert len(guild) == 108
source = work / "v55b_global"
cov = np.load(source / "macro_fd_v55b_phylo.npz")
ids = pd.Index(cov["names"]).get_indexer(guild.index)
assert min(ids) >= 0
lower = np.linalg.cholesky(cov["cov"][np.ix_(ids, ids)])
x = np.column_stack([np.ones(len(ids)), guild.log_BM])
y = guild[["log_AR", "log_WL"]].to_numpy()
beta = np.linalg.lstsq(solve_triangular(lower, x, lower=True), solve_triangular(lower, y, lower=True), rcond=None)[0]
wing = pd.DataFrame(y-x@beta, index=guild.index)
forest = pd.read_csv(source / "macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
env = {s:g.set_index("region")[["delta_cover","log1p_RH98","bottom_half_PAVD"]] for s,g in forest.groupby("species")}
pairs = list(itertools.product(guild.query("level=='open'").index, guild.query("level=='narrow'").index))
flags = []
for a,b in pairs:
    shared = env[a].index.intersection(env[b].index)
    ar, wl = (wing.loc[a] > wing.loc[b]).tolist()
    cover,height,profile = (env[a].loc[shared]-env[b].loc[shared]).mean()
    flags.append([ar,wl,ar and wl,len(shared)>0,cover<0,height>0,profile>0])
flags = pd.DataFrame(flags,columns=["AR_up","WL_up","both_up","shared","cover_down","height_up","profile_up"])
with zipfile.ZipFile(work/"phylacine_release.zip") as archive:
    data = archive.read(next(n for n in archive.namelist() if n.endswith("/Complete_phylogeny.nex")))
assert hashlib.sha256(data).hexdigest()=="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
text = data.decode("utf-8-sig")
labels = re.search(r"\btranslate\s+(.*?);",text,re.I|re.S).group(1)
names = {k:v.strip("'\"").lower() for k,v in (line.strip().split(maxsplit=1) for line in labels.strip().split(","))}
trees = re.findall(r"^\s*(?:tree|utree)\s+[^=]+=([^;]+);",text,re.M|re.I)
assert len(trees)==1000
rows = []
for tree_id in range(25,1000,50):
    tree = Phylo.read(io.StringIO(trees[tree_id].strip()+";"),"newick")
    paths = {}
    stack = [(tree.root,frozenset())]
    edge = 0
    while stack:
        node, path = stack.pop()
        if node.is_terminal():
            name = names[node.name]
            if name in guild.index:
                paths[name] = path
        for child in node.clades:
            edge += 1
            stack.append((child,path|{edge}))
    indices,cols = [],[]
    for j,(a,b) in enumerate(pairs):
        edges = paths[a] ^ paths[b]
        indices.extend(edges)
        cols.extend([j]*len(edges))
    matrix = csc_matrix((np.ones(len(cols)),(indices,cols)),shape=(edge+1,len(pairs)))
    for scope,keep in [("all",np.ones(len(pairs),bool)),("shared_region",flags.shared.to_numpy())]:
        m = matrix[:,keep]
        m = m[m.getnnz(axis=1)>0]
        count = int(keep.sum())
        one = np.ones(count)
        rules = [LinearConstraint(m,0,1)]
        def optimize(cost):
            res = milp(cost,integrality=one,bounds=Bounds(0,1),constraints=rules,options={"mip_rel_gap":0})
            assert res.success
            return int(round(res.fun))
        best = -optimize(-one)
        rules.append(LinearConstraint(one,best,best))
        domains = ["AR_up","WL_up","both_up"]
        if scope=="shared_region":
            domains += ["cover_down","height_up","profile_up"]
        for domain in domains:
            f = flags.loc[keep,domain].to_numpy(dtype=float)
            rows.append([tree_id,scope,count,best,domain,optimize(f),-optimize(-f)])
    print(tree_id,flush=True)
scores = pd.DataFrame(rows,columns=["tree","scope","candidate_pairs","max_paths","contrast","min_positive","max_positive"])
scores.to_csv(out/"independent_paths_results.csv",index=False)
print(scores.groupby(["scope","contrast"])[["max_paths","min_positive","max_positive"]].agg(["min","max"]))
