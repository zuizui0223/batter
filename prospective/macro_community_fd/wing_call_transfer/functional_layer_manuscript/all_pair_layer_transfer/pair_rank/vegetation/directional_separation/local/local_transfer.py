"""Score additions of 0, 1 or 2 local forests using only held effort and species totals."""
from argparse import ArgumentParser
from itertools import combinations, product
import zlib

import numpy as np
import pandas as pd
from scipy.special import expit, ndtri
from scipy.stats import binom, qmc
from threadpoolctl import threadpool_limits

from common import ATLANTIC, KEY, fits, inputs, write


class HeldPair:
    def __init__(self, panel, sites, power, seed):
        s1,s2 = sites
        groups = [panel[panel.forest==s] for s in sites]
        shared = set(groups[0].species)&set(groups[1].species)
        blocks = [g[g.species.isin(shared)].sort_values(["condition","species"]) for g in groups]
        raw = pd.concat(blocks,ignore_index=True)
        raw["row"] = np.arange(len(raw))
        unique = raw.drop_duplicates(["forest","species"]).reset_index(drop=True)
        index = pd.MultiIndex.from_frame(unique[["forest","species"]])
        self.lookup = index.get_indexer(pd.MultiIndex.from_frame(raw[["forest","species"]]))
        # Both calls to the fitted model see only these fields.
        self.query = unique[["forest","species","tip","canopy","profile","log_PF","log_AR"]]
        self.n = raw.records.to_numpy(int)
        self.effort = raw.effort_ratio.to_numpy()
        self.logeffort = np.log(self.effort)
        offsets, keys = [], []
        for (c1,g1),(c2,g2) in product(blocks[0].groupby("condition"),blocks[1].groupby("condition")):
            g1 = raw[(raw.forest==s1)&(raw.condition==c1)].set_index("species")
            g2 = raw[(raw.forest==s2)&(raw.condition==c2)].set_index("species")
            for a,b in combinations(sorted(set(g1.index)&set(g2.index)),2):
                keys.append((s1,s2,c1,c2,a,b))
                offsets.append((g1.at[a,"row"],g1.at[b,"row"],g2.at[a,"row"],g2.at[b,"row"]))
        self.keys = pd.DataFrame(keys,columns=KEY)
        self.indices = np.asarray(offsets,dtype=int).reshape(-1,4).T
        self.observed = self.change(self.standardize(raw.high.to_numpy()))
        stream = (seed+zlib.crc32(("5|calibration|"+"|".join(sites)).encode())) % 2**32
        self.m = 2**power
        if len(self.keys):
            sobol = qmc.Sobol(d=len(unique)+len(raw),scramble=True,seed=stream).random_base2(power)
            self.normals = ndtri(np.clip(sobol[:,:len(unique)],1e-15,1-1e-15))
            self.uniform = sobol[:,len(unique):]
            self.coef = (2*np.arange(self.m)+1-self.m)/self.m**2

    def standardize(self, high):
        return high/(high+self.effort*(self.n-high))

    def change(self, q):
        a,b,c,d = self.indices
        return np.abs(q[...,c]-q[...,d])-np.abs(q[...,a]-q[...,b])

    def predict(self, model):
        mu,cov = model(self.query,joint_forests=True)
        return self.simulate(mu,cov)

    def simulate(self, mu, cov):
        z = mu+self.normals@np.linalg.cholesky(cov).T
        upper = binom.ppf(self.uniform,self.n,expit(z[:,self.lookup]+self.logeffort))
        return self.change(self.standardize(upper))

    def score(self, draws):
        absolute = np.abs(draws-self.observed).mean(axis=0)
        spread = self.coef@np.sort(draws,axis=0)
        loss = absolute-spread
        signs = (draws>1e-12).astype(int)-(draws< -1e-12).astype(int)
        obs = (self.observed>1e-12).astype(int)-(self.observed< -1e-12).astype(int)
        brier = sum(((signs==k).mean(axis=0)-(obs==k))**2 for k in [-1,0,1])
        return loss,brier,absolute,spread,(draws.mean(axis=0)-self.observed)**2


def main(power):
    seed = {10:104,11:9301}[power]
    panel,kernel = inputs()
    profile = panel.drop_duplicates("forest").set_index("forest").profile
    tips = panel.drop_duplicates("species").set_index("species").tip
    atlas_species = set(panel.loc[panel.forest.isin(ATLANTIC),"species"])
    other = sorted(set(profile.index)-ATLANTIC)
    model_cache = {}
    all_rows = []
    for sites in combinations(other,2):
        target = HeldPair(panel,sites,power,seed)
        if target.keys.empty:
            continue
        pool = sorted(set(other)-set(sites))
        for n in range(len(pool)+1):
            for donors in combinations(pool,n):
                if donors not in model_cache:
                    train = panel[panel.forest.isin(ATLANTIC|set(donors))]
                    nearest = (1-kernel[np.ix_(tips.to_numpy(),train.tip.unique())]).min(axis=1)
                    model_cache[donors] = fits(train,kernel),pd.Series(nearest,index=tips.index)
                models,nearest = model_cache[donors]
                scores = [target.score(target.predict(m)) for m in models]
                distance = np.mean((profile.loc[list(sites)]-profile[donors[0]])**2) if n==1 else np.nan
                records = target.keys.assign(donors="|".join(donors) or "none",number=n,profile_dist=distance)
                for label,values in zip(["control","call"],scores):
                    for suffix,v in zip(["","_brier","_absolute","_spread","_squared"],values):
                        records[label+suffix] = v
                records["known_atlantic"] = records.a.isin(atlas_species).astype(int)+records.b.isin(atlas_species).astype(int)
                records["mean_tip_distance"] = (records.a.map(nearest)+records.b.map(nearest))/2
                all_rows.append(records)
    write(pd.concat(all_rows,ignore_index=True),f"held_{2**power}.csv.gz")


if __name__=="__main__":
    cli = ArgumentParser()
    cli.add_argument("--power",type=int,choices=[10,11],default=10)
    with threadpool_limits(1):
        main(cli.parse_args().power)
