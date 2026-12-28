"""Range opportunity, restricted species-label nulls, and repeated field contrasts."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


HERE = Path(__file__).resolve().parent
SEED = 20261207
TRAITS = ["stratum","plant","vertebrate","invertebrate"]


def write(df, path):
    df.to_csv(path,index=False,lineterminator="\n",float_format="%.9g")


def shared(x, mask):
    selected = x[:, mask]
    return (selected @ selected.T).toarray()


def count_same(labels):
    n = np.bincount(labels)
    return int((n * (n-1) // 2).sum())


def overlaps(db, out):
    roster = pd.read_sql("""SELECT * FROM macro_species_support
            WHERE stratum IS NOT NULL ORDER BY taxon_id""",db)
    labels, classes = pd.factorize(pd.MultiIndex.from_frame(roster[TRAITS]),sort=True)
    major = np.bincount(labels).argmax()
    member = pd.read_sql("SELECT taxon_id,parent_id FROM map_membership",db)
    match = pd.Index(roster.taxon_id).get_indexer(member.taxon_id)
    has = match >= 0
    n = len(roster)
    x = csr_matrix((np.ones(has.sum(),dtype=np.int32),(match[has],member.parent_id[has])),shape=(n,51120))
    atlas = pd.read_sql("SELECT parent_id,forest_H1_quality,range_window FROM map_grid",db)
    g = shared(x,atlas.parent_id)
    f = shared(x,atlas.loc[atlas.forest_H1_quality.eq(1),"parent_id"])
    i,j = np.triu_indices(n,1)
    family = roster.family.to_numpy()
    scopes = [
        ("global_1",g[i,j]>=1),("global_3",g[i,j]>=3),("forest_1",f[i,j]>=1),
        ("global_1_within_family",(g[i,j]>=1)&(family[i]==family[j])),
        ("global_1_between_family",(g[i,j]>=1)&(family[i]!=family[j])),
        ("global_1_excluding_largest",g[i,j]>=1)]
    same_family = family[i] == family[j]
    possible = len(i)
    full = count_same(labels)
    within = int(((labels[i]==labels[j]) & same_family).sum())
    pair_den = [possible,possible,possible,int(same_family.sum()),int((~same_family).sum()),int((labels!=major).sum())*((labels!=major).sum()-1)//2]
    same_den = [full,full,full,within,full-within,count_same(labels[labels!=major])]
    edge_i,edge_j=i[scopes[0][1]],j[scopes[0][1]]
    filters = [mask[scopes[0][1]] for _,mask in scopes]
    counts_all = [int(mask.sum()) for _,mask in scopes]
    counts_all[-1]=int(((labels[edge_i]!=major)&(labels[edge_j]!=major)).sum())

    def count(labels_now):
        a,b = labels_now[edge_i],labels_now[edge_j]
        equal = a==b
        return [np.count_nonzero(equal & filt) for filt in filters[:-1]]+[np.count_nonzero(equal & (a!=major))]

    observed = count(labels)
    outputs = []
    for level,keys in (("family",["family"]),("genus",["family","genus"])):
        blocks=[np.array(idx) for idx in roster.groupby(keys).indices.values() if len(set(labels[idx]))>1]
        rng=np.random.default_rng(SEED+(level=="genus"))
        simulated=[]
        for _ in range(999):
            shuffled=labels.copy()
            for idx in blocks:
                shuffled[idx]=rng.permutation(labels[idx])
            simulated.append(count(shuffled))
        sims=np.array(simulated)
        for k,(name,_) in enumerate(scopes):
            den=same_den[k]
            obs=observed[k]
            vals=sims[:,k]
            outputs.append(dict(domain=name,null=level,taxa=n if k!=5 else int((labels!=major).sum()),
                possible_pairs=pair_den[k],possible_same_pairs=den,overlap_pairs=counts_all[k],
                overlap_same_pairs=obs,p_overlap_same=obs/den,
                p_overlap_different=(counts_all[k]-obs)/(pair_den[k]-den),
                null_mean=vals.mean()/den,null_q025=np.quantile(vals,.025)/den,
                null_q975=np.quantile(vals,.975)/den,p_lower=(1+sum(vals<=obs))/1000,
                p_upper=(1+sum(vals>=obs))/1000,movable_taxa=sum(map(len,blocks))))
    write(pd.DataFrame(outputs),out/"global_overlap.csv")
    regional=[]
    for region,frame in atlas.groupby("range_window"):
        m=shared(x,frame.parent_id)
        active=np.flatnonzero(np.diag(m))
        a,b=np.triu_indices(len(active),1)
        l,r=active[a],active[b]
        eq=labels[l]==labels[r]
        common=m[l,r]>=1
        regional.append(dict(region=region,cells=len(frame),positive_cells=int(x[:,frame.parent_id].getnnz(axis=0).astype(bool).sum()),
                             classified_taxa=len(active),possible_pairs=len(a),same_pairs=eq.sum(),
                             overlap_pairs=common.sum(),same_overlap_pairs=(common&eq).sum(),
                             p_overlap_same=common[eq].mean(),p_overlap_different=common[~eq].mean()))
    write(pd.DataFrame(regional),out/"regional_overlap.csv")
    return roster,labels,g,f


def field(db, out, roster, labels, g, f):
    name_to_id=dict(zip(roster.species,range(len(roster))))
    rows=pd.read_sql("""SELECT forest,method,condition,species,low,high,records,effort_ratio
        FROM layer_counts WHERE counts_missing=0 AND effort_ratio>0 AND low>=0 AND high>=0""",db)
    pairs=[]
    for threshold in [5,10]:
        for (forest,method,condition),panel in rows[rows.records>=threshold].groupby(["forest","method","condition"]):
            odds={row.species:np.log((row.high+.5)/(row.low+.5)/row.effort_ratio) for row in panel.itertuples()}
            for a,b in combinations(sorted(odds),2):
                pairs.append((threshold,forest,method,condition,a,b,odds[a]-odds[b]))
    contrasts=pd.DataFrame(pairs,columns=["min_records","forest","method","condition","a","b","diff_log_odds"])
    local=(contrasts.groupby(["min_records","method","a","b","forest"],as_index=False)
             .agg(diff_log_odds=("diff_log_odds","mean"),conditions=("condition","nunique")))
    def tier(a,b):
        i,j=name_to_id.get(a),name_to_id.get(b)
        if i is None or j is None:
            return "unknown"
        return "same" if labels[i]==labels[j] else "different"
    local["strategy"]=[tier(a,b) for a,b in zip(local.a,local.b)]
    write(local,out/"forest_pair_contrasts.csv")
    detail=[]
    for key,group in local.groupby(["min_records","method","a","b","strategy"]):
        v=group.diff_log_odds.to_numpy()
        up,down=int((v>1e-10).sum()),int((v < -1e-10).sum())
        detail.append((*key,len(v),up,down,len(v)-up-down,np.median(np.abs(v)),v.min(),v.max()))
    detail=pd.DataFrame(detail,columns=["min_records","method","a","b","strategy","forests","a_higher","b_higher","ties","median_abs_log_odds","min_log_odds","max_log_odds"])
    write(detail,out/"observed_pair_summary.csv")
    counts=[]
    for key,group in detail.groupby(["min_records","method","strategy"]):
        for k in [1,2,3]:
            h=group[group.forests>=k]
            comparable=h[h.a_higher+h.b_higher>=2]
            reversed_=comparable.a_higher.gt(0)&comparable.b_higher.gt(0)
            counts.append((*key,k,len(h),len(comparable),int(reversed_.sum()),int((~reversed_).sum())))
    write(pd.DataFrame(counts,columns=["min_records","method","strategy","min_forests","pairs","two_nontied_forests","both_orders_seen","one_order_only"]),out/"observed_coverage.csv")

    overlap=[]
    i,j=np.triu_indices(len(roster),1)
    species=roster.species.to_numpy()
    for threshold in [5,10]:
        by_pair=defaultdict(set)
        for r in local[local.min_records==threshold].itertuples():
            by_pair[(r.a,r.b)].add(r.forest)
        for domain,keep in [("mapped",(g[i,j]>0)),("forest",(f[i,j]>0))]:
            for same in [True,False]:
                chosen=keep & ((labels[i]==labels[j])==same)
                counts=np.array([len(by_pair.get(tuple(sorted((species[a],species[b]))),())) for a,b in zip(i[chosen],j[chosen])])
                for k in [1,3]:
                    overlap.append((threshold,domain,"same" if same else "different",k,len(counts),int((counts>=k).sum())))
    write(pd.DataFrame(overlap,columns=["min_records","range_support","strategy","min_survey_forests","mapped_pairs","field_supported_pairs"]),out/"field_map_bridge.csv")


def run(path,out):
    out.mkdir(parents=True,exist_ok=True)
    with sqlite3.connect(f"{path.resolve().as_uri()}?mode=ro",uri=True) as db:
        roster,labels,g,f=overlaps(db,out)
        field(db,out,roster,labels,g,f)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("database",type=Path)
    p.add_argument("--output",type=Path,default=HERE/"results")
    args=p.parse_args()
    run(args.database,args.output)
