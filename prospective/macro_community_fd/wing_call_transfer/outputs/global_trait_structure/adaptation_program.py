"""Outcome-blind phylogenetic matching with replicated label and region diagnostics."""
import hashlib
import io
import itertools
import re
import subprocess
import argparse
from functools import lru_cache
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from docx import Document
from scipy.linalg import null_space, solve_triangular
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix
from scipy.stats import t
from ancestral_bounds import state_bounds

out = Path(__file__).resolve().parent
work = out.parents[1] / "work"
parser=argparse.ArgumentParser()
parser.add_argument("--support",choices=["region","shared","substantial"],default="region")
parser.add_argument("--family-deletions",action="store_true")
args=parser.parse_args()
support=args.support
suffix="" if support=="region" else "_"+support
if args.family_deletions:
    suffix+="_family_deletions"
root = "prospective/macro_community_fd/wing_call_transfer/outputs/guild_pgls_108"
blob = subprocess.check_output(["git","-C",str(work/"batter-macro-sync"),"show","5f24daa:"+root+"/species_guilds.csv"])
guild = pd.read_csv(io.BytesIO(blob)).set_index("species").query("level in ['open','edge','narrow']").sort_index()
assert len(guild)==108
external_bytes = (work/"guild_s2_original").read_bytes()
assert hashlib.sha256(external_bytes).hexdigest()=="55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae"
external = {}
for row in Document(io.BytesIO(external_bytes)).tables[0].rows[1:]:
    genus, species, _, code = [c.text.strip() for c in row.cells[:4]]
    if all(re.fullmatch("[a-zA-Z-]+", word) for word in (genus,species)) and code in ["OA","NF","NG","EA","ET"]:
        name = (genus+"_"+species).lower()
        assert name not in external
        external[name] = {"OA":"open","NG":"narrow","NF":"narrow","EA":"edge","ET":"edge"}[code]
common = guild.index.intersection(external)
assert len(common)==58
rosters = {"original":guild.level, "certain":guild.loc[~guild.uncertain,"level"],
           "common_original":guild.loc[common,"level"],"common_external":pd.Series(external).loc[common]}
if args.family_deletions:
    rosters={tag+"__"+family:lab[guild.loc[lab.index,"family"]!=family]
             for tag,lab in rosters.items() if tag in ["original","common_external"]
             for family in sorted(guild.loc[lab.index,"family"].unique())}
elif support=="region":
    pd.DataFrame(rosters).to_csv(out/"adaptation_rosters.csv",index_label="species")
data = work/"v55b_global"
forest = pd.read_csv(data/"macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
endpoints = ["delta_cover","log1p_RH98","bottom_half_PAVD"]
env = {s:g.set_index("region")[endpoints] for s,g in forest.groupby("species")}
if support!="region":
    directory=work/"v51b_pair_overlap"
    for file,digest in [("macro_fd_v51b_membership.npz","8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e"),("macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f")]:
        assert hashlib.sha256((directory/file).read_bytes()).hexdigest()==digest
    membership=np.load(directory/"macro_fd_v51b_membership.npz")
    grid=np.load(directory/"macro_fd_v51b_availability.npz")
    names_idx=pd.Index(membership["names"])
    occupied=membership["guard24"]==1
    mask={reg:grid["region"]==i for i,reg in enumerate(grid["regions"])}

@lru_cache(None)
def eligible_regions(a,b):
    regions=env[a].index.intersection(env[b].index)
    if support=="region":
        return list(regions)
    i,j=names_idx.get_indexer([a,b])
    assert min(i,j)>=0
    shared=[]
    for region in regions:
        ia,ib=occupied[i,mask[region]],occupied[j,mask[region]]
        both=(ia&ib).sum()
        if both and (support=="shared" or (both>=100 and both/(ia|ib).sum()>=.1)):
            shared.append(region)
    return shared
cov = np.load(data/"macro_fd_v55b_phylo.npz")
cov = pd.DataFrame(cov["cov"],index=cov["names"],columns=cov["names"])
with zipfile.ZipFile(work/"phylacine_release.zip") as archive:
    raw = archive.read(next(n for n in archive.namelist() if n.endswith("/Complete_phylogeny.nex")))
assert hashlib.sha256(raw).hexdigest()=="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
text = raw.decode("utf-8-sig")
labels = re.search(r"\btranslate\s+(.*?);",text,re.I|re.S).group(1)
names = {k:v.strip("'\"").lower() for k,v in (line.strip().split(maxsplit=1) for line in labels.strip().split(","))}
trees = re.findall(r"^\s*(?:tree|utree)\s+[^=]+=([^;]+);",text,re.M|re.I)
assert len(trees)==1000
selected = []
ancestry = []
for tree_id in range(25,1000,50):
    tree = Phylo.read(io.StringIO(trees[tree_id].strip()+";"),"newick")
    stack = [(tree.root,frozenset())]
    lengths,paths = [],{}
    while stack:
        node,path = stack.pop()
        if node.is_terminal() and names[node.name] in guild.index:
            paths[names[node.name]] = path
        for child in node.clades:
            idx = len(lengths)
            lengths.append(child.branch_length)
            stack.append((child,path|{idx}))
    for tag,lab in rosters.items():
        if support=="region" and not args.family_deletions:
            ancestry.append([tree_id,tag,*state_bounds(tree.root,names,lab.to_dict())])
        pairs,indices,cols,distances = [],[],[],[]
        for a,b in itertools.product(sorted(lab[lab=="open"].index), sorted(lab[lab=="narrow"].index)):
            regions = eligible_regions(a,b)
            if not len(regions):
                continue
            edges = paths[a]^paths[b]
            cols.extend([len(pairs)]*len(edges))
            indices.extend(edges)
            distances.append(sum(lengths[e] for e in edges))
            pairs.append((a,b))
        n = len(pairs)
        m = csc_matrix((np.ones(len(cols)),(indices,cols)),shape=(len(lengths),n))
        rules = [LinearConstraint(m[m.getnnz(axis=1)>0],0,1)]
        def solve(cost):
            fit = milp(cost,integrality=np.ones(n),bounds=Bounds(0,1),constraints=rules,options={"mip_rel_gap":0})
            assert fit.success
            return fit.x>.5
        best = solve(-np.ones(n)).sum()
        rules.append(LinearConstraint(np.ones(n),best,best))
        nearest = solve(distances)
        rules.append(LinearConstraint(distances,-np.inf,np.dot(nearest,distances)+1e-6))
        rng = np.random.default_rng(61027)
        picked = solve(rng.uniform(size=n))
        assert picked.sum()==best and np.max(m@picked.astype(int))==1
        for k in np.flatnonzero(picked):
            a,b=pairs[k]
            selected.append((tag,tree_id,a,b,distances[k]))
chosen = pd.DataFrame(selected,columns=["roster","tree","open","narrow","path_length"])
if ancestry:
    pd.DataFrame(ancestry,columns=["tree","roster","min_changes","direct_min","to_open_min","direct_max","to_open_max"]).to_csv(out/"adaptation_ancestral_bounds.csv",index=False)
chosen.to_csv(out/f"adaptation_matched_pairs{suffix}.csv",index=False)

def holm(p):
    order=np.argsort(p)
    result=np.empty_like(p)
    result[order]=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    return result

traits=["log_WL","log_AR","log_PF","log_duration","log_band"]
summary,regional=[],[]
for tag,lab in rosters.items():
    contrasts=chosen[chosen.roster==tag].copy()
    contrasts["weight"]=1/(20*contrasts.groupby("tree").tree.transform("size"))
    w=np.zeros(len(lab))
    regional_rows=[]
    for row in contrasts.itertuples():
        w[lab.index.get_loc(row.open)]+=row.weight
        w[lab.index.get_loc(row.narrow)]-=row.weight
        regions=eligible_regions(row.open,row.narrow)
        for region in regions:
            delta=env[row.open].loc[region]-env[row.narrow].loc[region]
            regional_rows.append([row.tree,row.open,row.narrow,region,*delta])
    byregion=pd.DataFrame(regional_rows,columns=["tree","open","narrow","region",*endpoints])
    for region in ["all",*sorted(byregion.region.unique())]:
        options=[("all",byregion)] if region=="all" else [("only",byregion[byregion.region==region]),("omit",byregion[byregion.region!=region])]
        for mode,sub in options:
            if sub.empty:
                continue
            per_pair=sub.groupby(["tree","open","narrow"])[endpoints].mean()
            per_tree=per_pair.groupby("tree").mean()
            regional.append([tag,mode,region,len(per_tree),len(sub[["open","narrow"]].drop_duplicates()),*per_tree.mean()])
    for lam in [1,0.5]:
        mat=lam*cov.loc[lab.index,lab.index].to_numpy()+(1-lam)*np.eye(len(lab))
        lower=np.linalg.cholesky(mat)
        x=np.column_stack([np.ones(len(lab)),guild.loc[lab.index,"log_BM"]])
        basis=null_space(solve_triangular(lower,x,lower=True).T)
        residual=basis.T@solve_triangular(lower,guild.loc[lab.index,traits],lower=True)
        weight=w@lower@basis
        observed=weight@residual
        rng=np.random.default_rng(20261201)
        draws=9999
        null=np.array([weight@((rng.choice([-1,1],len(weight))[:,None])*residual[rng.permutation(len(weight))]) for _ in range(draws)])
        p=(1+np.sum(null>=observed,axis=0))/(1+draws)
        p[2:]=(1+np.sum(abs(null[:,2:])>=abs(observed[2:]),axis=0))/(1+draws)
        adj=np.r_[holm(p[:2]),holm(p[2:])]
        cosine=observed/(np.linalg.norm(weight)*np.linalg.norm(residual,axis=0))
        df=len(weight)-1
        tstat=cosine*np.sqrt(df/(1-cosine**2))
        spherical=np.r_[t.sf(tstat[:2],df),2*t.sf(abs(tstat[2:]),df)]
        spherical_adj=np.r_[holm(spherical[:2]),holm(spherical[2:])]
        for i,trait in enumerate(traits):
            summary.append([tag,lam,len(lab),trait,100*np.expm1(observed[i]),p[i],adj[i],spherical[i],spherical_adj[i]])
pd.DataFrame(regional,columns=["roster","mode","region","trees","unique_pairs",*endpoints]).to_csv(out/f"adaptation_forest_regions{suffix}.csv",index=False)
result=pd.DataFrame(summary,columns=["roster","lambda","roster_n","trait","pct","p","p_holm","p_spherical","p_spherical_holm"])
result.to_csv(out/f"adaptation_trait_null{suffix}.csv",index=False)
print(result[result["lambda"]==1].round(4).to_string(index=False))
