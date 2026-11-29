"""Score all eligible pairings sharing a documented observation method and basis.

Uses the broad strict provider-year-pair models for training, holding the scored
provider out of both regions. The stricter protocol/basis target is test-only.
"""
import itertools
import json
import sys

import numpy as np
import pandas as pd
import validation as cv

sys.path.insert(0,str(cv.HERE.parent/"protocol"))
from method_support import load_screened_records
from prepare import reconstruct


def target_arrays(f, a, b, roster):
    _,_,inputs,_,features,_ = reconstruct()
    species=dict(zip(roster.species_key,roster.index))
    df=f.loc[f.protocol.ne(""),["region","dataset_key","year","basis","protocol","bx","by","cell","key","R50"]].drop_duplicates()
    arrays,frames=[],[]
    for region,(side,data,src) in enumerate(zip(("south","north"),(a,b),inputs)):
        keys=["cell_x","cell_y"]
        sorted_raw=src[keys+features].copy()
        sorted_raw[features]=sorted_raw[features].apply(pd.to_numeric,errors="raise")
        sorted_raw=sorted_raw.drop_duplicates().sort_values(keys)
        assert np.array_equal(sorted_raw[features].to_numpy(),data["raw"])
        cells={v:i for i,v in enumerate(sorted_raw[keys].itertuples(index=False,name=None))}
        block_codes={tuple(k):i for i,k in enumerate(data["block_keys"])}
        rows,meta=[],[]
        for group,sub in df.loc[df.region==side].groupby(["dataset_key","year","basis","protocol","bx","by"]):
            provider,year,basis,protocol,bx,block_y=group
            by={species[t]:np.array([cells[u] for u in z.cell],int) for t,z in sub.groupby("key")}
            for i,j in itertools.combinations(sorted(by),2):
                first=np.repeat(by[i],len(by[j]))
                second=np.tile(by[j],len(by[i]))
                keep=first!=second
                if not keep.any():
                    continue
                first,second=first[keep],second[keep]
                g=len(meta);m=len(first)
                rows.append(np.column_stack([np.full(m,i),np.full(m,j),first,second,np.full(m,g)]))
                meta.append((g,provider,year,basis,protocol,int(bx),int(block_y)))
        z=np.concatenate(rows)
        gm=pd.DataFrame(meta,columns=["group","provider","year","basis","protocol","bx","by"])
        gb=np.array([block_codes[(x,y)] for x,y in gm[["bx","by"]].itertuples(index=False,name=None)])
        fields=dict(zip(("sa","sb","ca","cb","gi"),z.T))
        arrays.append(dict(**fields,z=z,gb=gb,raw=data["raw"],sources=gm.provider.tolist()))
        rowsf=gm.iloc[z[:,-1]].reset_index(drop=True)
        rowsf["region"]=region;rowsf["row"]=np.arange(len(rowsf))
        rowsf["a"]=z[:,0];rowsf["b"]=z[:,1]
        frames.append(rowsf)
    rows=pd.concat(frames,ignore_index=True)
    rows["block"]=rows.groupby(["bx","by"]).ngroup()
    rows["cell"]=rows.groupby(["provider","year","basis","protocol","a","b"]).ngroup()
    return arrays,cv.match(rows)


def main():
    a,b,ro,features=cv.load_data()
    cv.DATA=(a,b);cv.AR=ro.AR.to_numpy()
    general=cv.source_frame(a,b)
    general["cell"]=general.groupby(["provider","year","a","b"]).ngroup()
    general=cv.match(general)
    rec,_,_=load_screened_records()
    target,strict=target_arrays(rec,a,b,ro)
    matched=json.loads((cv.HERE.parent/"protocol/support.json").read_text())["matching"][-1]
    assert strict.cell.nunique()==matched["shared_strata"]
    assert strict.groupby("region").size().tolist()==[matched[s+"_uncapped_cell_pairs"] for s in ("south","north")]
    scores=[]
    foldchecks=[]
    for ind,src in enumerate(sorted(strict.provider.unique())):
        train=cv.match(general[general.provider!=src])
        te=strict[strict.provider==src].copy()
        ids=cv.largest_component(train)
        assert len(ids)==10 and set(te.provider).isdisjoint(train.provider)
        refs=general[general.provider==src].copy()
        before,_=cv.model_score(train,refs,ids)
        refs[cv.COLUMNS]=before
        baseline,_=cv.summarize(refs)
        # Independent frozen-score replay from that provider's published source fold.
        historical=pd.read_csv(cv.HERE/"provider_scores.csv").query("match=='provider_year_pair' and holdout=='provider' and roster=='fixed'")
        ranks=sorted(general.provider.unique())
        rv=historical.loc[historical.provider_index==ranks.index(src),cv.DELTAS].iloc[0]
        err=max(abs(baseline["gains"][k]["estimate"]-rv[k]) for k in cv.DELTAS)
        assert err<1e-10
        values,_=cv.model_score(train,te,ids,test_data=target)
        te[cv.COLUMNS]=values
        scores.append(te)
        each,_=cv.summarize(te)
        foldchecks.append({"provider_index":ind,"training_n_by_region":train.groupby("region").size().tolist(),
              "test_n_by_region":each["n_by_region"],"matched_strata":each["n_cells_matched"],
              "species_pairs":each["n_species_pairs"],"baseline_fold_max_score_error":err,
              "scores":each["scores"],"gains":{k:each["gains"][k]["estimate"] for k in cv.DELTAS}})
    full,_=cv.summarize(pd.concat(scores))
    output={"analysis":"Exploratory external scoring conditioned on identical documented basis/protocol at both endpoints and in both regions; each target provider held out of both regions",
            "n_uncapped_target_by_region":full["n_by_region"],"matched_protocols":int(strict.protocol.nunique()),
            "n_providers":full["n_providers"],"n_blocks_by_region":full["n_blocks_by_region"],
            "n_strata":full["n_cells_matched"],"n_pairs":full["n_species_pairs"],"n_taxa":full["n_taxa"],
            "summary":full,"by_provider":foldchecks}
    (cv.HERE/"method_validation.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    print(json.dumps(foldchecks,indent=2))
    print(full["gains"])


if __name__=="__main__":
    main()
