"""Test the information lost in a horizontal projection on the same held-out records."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import nchypergeom_fisher

HERE = Path(__file__).resolve().parent
PAIR = ["a","b"]


def main():
    counts = pd.read_csv(HERE/"exact_pair_counts.csv")
    models = pd.read_csv(HERE/"forest_holdouts.csv")
    out = []
    for cut in (1,5,10):
        f = counts[counts.minimum >= cut]
        for r in f.itertuples():
            na,nb = int(r.low_a+r.high_a),int(r.low_b+r.high_b)
            upper = int(r.high_a+r.high_b)
            lo,hi = max(0,upper-na),min(upper,nb)
            assert lo <= r.high_b <= hi
            base = float(nchypergeom_fisher.logpmf(r.high_b,na+nb,nb,upper,1.))
            donor = f[(f.a==r.a)&(f.b==r.b)&(f.forest!=r.forest)]
            options=[("flat","common_layer",0.,0)]
            if len(donor):
                # Equal source landscape weights. Pairwise odds remain identifiable when
                # the upper:lower effort ratio is shared by both captures in a panel.
                gap_by_forest = donor.groupby("forest")["observed"].mean()
                options.append(("observed","other_forest_same_pair",gap_by_forest.mean(),len(gap_by_forest)))
            held = models[(models.minimum==cut)&(models.a==r.a)&(models.b==r.b)&
                          (models.forest==r.forest)&(models.condition==r.condition)]
            options.extend((m.cohort,m.model,m.predicted_logodds_gap,m.training_forests) for m in held.itertuples())
            for roster, model, gap, nforest in options:
                distribution = nchypergeom_fisher(na+nb,nb,upper,np.exp(gap))
                lp = float(distribution.logpmf(r.high_b))
                expected = float(distribution.mean()) if lo < hi else float(lo)
                out.append(dict(cut=cut,a=r.a,b=r.b,forest=r.forest,condition=r.condition,informative=lo<hi,
                    n_a=na,n_b=nb,total_upper=upper,observed_upper_b=int(r.high_b),expected_upper_b=expected,
                    roster=roster,model=model,
                    train_forests=nforest,predicted_log_odds_ratio=gap,log_prob_table=lp,flat_log_prob=base,
                    gain_nats=lp-base,gain_nats_per_capture=(lp-base)/(na+nb)))
    data=pd.DataFrame(out)
    assert np.isfinite(data.gain_nats).all()
    assert (data.loc[~data.informative,"gain_nats"].abs()<1e-9).all()
    data.to_csv(HERE/"horizontal_vs_layer_scores.csv",index=False,float_format="%.10g",lineterminator="\n")
    print(data.query("cut==5 and roster=='joint_HME3'").pivot_table(index="forest",columns="model",values="gain_nats"))


if __name__=="__main__":
    main()
