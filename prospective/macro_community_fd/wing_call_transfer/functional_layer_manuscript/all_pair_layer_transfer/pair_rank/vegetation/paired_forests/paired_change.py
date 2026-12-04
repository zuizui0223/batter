"""Condition away the common pair effect to score changes between two unseen forests."""
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
from structure_sdm import training
from validate_profiles import EXTERNAL, MODELS, make_predictor, normal_grid, sample, ConditionalTable

CONTROL = "traits_canopy_profile"
CALL = "call_interaction"
WING = "wing_interaction"
MODELS_USED = ["BM",CONTROL,CALL,WING]
SETTINGS = [("primary",5,"profile"),("ten",10,"profile"),("alternate",5,"alternative"),
            ("neighborhood",5,"neighborhood")]


def write(frame, filename):
    compression = {"method":"gzip","mtime":0} if filename.endswith(".gz") else None
    frame.to_csv(OUT/filename,index=False,float_format="%.12g",lineterminator="\n",compression=compression)


class MatchedTable:
    def __init__(self, counts):
        a1,b1,a2,b2 = counts
        self.tables = [ConditionalTable(int(a.records),int(b.records),int(a.high+b.high),int(b.high))
                       for a,b in [(a1,b1),(a2,b2)]]
        one,two = self.tables
        total_b = int(b1.high+b2.high)
        keep = (total_b-two.x>=one.x.min()) & (total_b-two.x<=one.x.max())
        self.x = two.x[keep]
        i = total_b-self.x-one.x.min()
        self.log_coef = one.log_coef[i]+two.log_coef[keep]
        self.observation = int(b2.high-self.x.min())
        s1,s2 = one.sign[i],two.sign[keep]
        self.cat = np.where((s1*s2)==-1,1+s2,1)
        self.outcome = self.cat[self.observation]
        self.can_reverse = np.unique(self.cat).size>1
        neutral = np.exp(self.log_coef-logsumexp(self.log_coef))
        centered = self.x - neutral@self.x
        variance = neutral@(centered**2)
        self.z_observed = centered[self.observation]/np.sqrt(variance) if len(self.x)>1 else np.nan

    def score(self, mean, sd, nodes, weights):
        effect, w = (mean+sd*nodes,weights) if sd else (np.array([mean]),np.ones(1))
        logp = self.log_coef[:,None]+(self.x-self.x.min())[:,None]*effect
        logp -= logsumexp(logp,axis=0)
        loss = -logsumexp(logp[self.observation]+np.log(w))
        masses = np.bincount(self.cat,weights=np.exp(logp)@w,minlength=3)
        assert abs(masses.sum()-1)<1e-10
        brier = np.sum((masses-np.eye(3)[self.outcome])**2) if self.can_reverse else np.nan
        return (loss,brier,*masses)


def contrasts(fit, query, pairs):
    mu,cov = fit(query,joint_forests=True)
    h = len(query)//2
    # B2 - A2 - B1 + A1. First difference across forests to retain shared parameter covariance.
    change = mu[h:]-mu[:h]
    cov_change = cov[h:,h:]+cov[:h,:h]-cov[h:,:h]-cov[:h,h:]
    i,j = np.asarray(pairs).T
    var = cov_change[i,i]+cov_change[j,j]-2*cov_change[i,j]
    assert var.min()>=2.-1e-8
    return np.column_stack((change[j]-change[i],np.sqrt(np.maximum(var,2.))))


def forecasts(panel,K,setting):
    nodes,weights = normal_grid()
    results = []
    census = []
    groups = {f:{c:g.set_index("species",drop=False) for c,g in site.groupby("condition")}
              for f,site in panel.groupby("forest")}
    for split in ["two_forests","five_together"]:
        forests = sorted(groups if split=="two_forests" else set(groups)&EXTERNAL)
        cache = {}
        for s1,s2 in combinations(forests,2):
            withheld = tuple(sorted(EXTERNAL)) if split=="five_together" else (s1,s2)
            train = panel[~panel.forest.isin(withheld)]
            if withheld not in cache:
                cache[withheld] = {}
                for m in MODELS_USED:
                    base,profile,interaction = MODELS[m]
                    cache[withheld][m] = make_predictor(train,K,base,profile_column="vegetation" if profile else None,
                                                        profile_traits=interaction)
            fits = cache[withheld]
            for (c1,g1),(c2,g2) in product(groups[s1].items(),groups[s2].items()):
                common = sorted(set(g1.index)&set(g2.index))
                if len(common)<2:
                    census.append((setting,split,s1,s2,c1,c2,len(common),0,0,0))
                    continue
                assert g1.effort_ratio.nunique()==g2.effort_ratio.nunique()==1
                query = pd.concat([g1.loc[common],g2.loc[common]],ignore_index=True)
                pairs = list(combinations(range(len(common)),2))
                moments = {m:contrasts(fit,query,pairs) for m,fit in fits.items()}
                assert np.allclose(moments["BM"],[0.,np.sqrt(2.)],atol=1e-10,rtol=0)
                count_informative = count_reverse = 0
                for k,(i,j) in enumerate(pairs):
                    a,b = common[i],common[j]
                    counts = [g1.loc[a],g1.loc[b],g2.loc[a],g2.loc[b]]
                    tab = MatchedTable(counts)
                    if len(tab.x)==1:
                        continue
                    count_informative += 1
                    count_reverse += int(tab.can_reverse)
                    variants = {m:arr[k] for m,arr in moments.items()}
                    variants["zero_point"] = (0.,0.)
                    for m in [CONTROL,CALL]:
                        variants[m+"_point"] = (moments[m][k,0],0.)
                    for m,(mean,sd) in variants.items():
                        scores = tab.score(mean,sd,nodes,weights)
                        results.append((setting,split,s1,s2,c1,c2,a,b,m,mean,sd,
                                        g1.loc[b,"log_PF"]-g1.loc[a,"log_PF"],
                                        g2.vegetation.iat[0]-g1.vegetation.iat[0],
                                        tab.z_observed,tab.outcome-1,tab.can_reverse,len(tab.x),*scores))
                census.append((setting,split,s1,s2,c1,c2,len(common),len(pairs),count_informative,count_reverse))
    cols = ("setting holdout s1 s2 c1 c2 a b model change_log_odds sd delta_log_frequency delta_profile "
            "null_standardized_change reversal_direction can_reverse feasible_tables log_loss reversal_brier "
            "p_a_takes_upper p_no_strict_switch p_b_takes_upper").split()
    return pd.DataFrame(results,columns=cols), pd.DataFrame(census,columns=(
        "setting holdout s1 s2 c1 c2 common_species candidate_tables informative_tables reversal_scorable_tables").split())


def main():
    initial,k = training()
    rows,cover = [],[]
    for setting,cutoff,col in SETTINGS:
        panel = sample(initial,cutoff).assign(vegetation=lambda g:g[col])
        assert not panel.vegetation.isna().any()
        pred,census = forecasts(panel,k,setting)
        rows.append(pred)
        cover.append(census)
        print(setting,len(pred),flush=True)
    write(pd.concat(rows,ignore_index=True),"predictions.csv.gz")
    write(pd.concat(cover,ignore_index=True),"table_support.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
