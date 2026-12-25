"""Bounded Iwokrama contrasts and posterior change of the AR contrast with canopy."""
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve

from analysis import HERE, SEEDS, kernel, phylogeny, roster


def main():
    iw=pd.read_csv(HERE/"iwokrama_inventory.csv").sort_values("species")
    rows=[]
    for diet in [100,50]:
        for minimum in [5,10]:
            condition=iw.plant.eq(100) if diet==100 else iw.plant.gt(50)
            retained=iw[condition & iw.minimum.ge(minimum) & iw.AR.gt(0)]
            for a,b in combinations(retained.itertuples(),2):
                lo=a.corrected_q_min-b.corrected_q_max
                hi=a.corrected_q_max-b.corrected_q_min
                observed=1 if lo>0 else -1 if hi<0 else 0
                ar_sign=np.sign(a.AR-b.AR)
                score=(1+ar_sign*observed)/2 if observed else np.nan
                rows.append(dict(diet=diet,min_n=minimum,a=a.species,b=b.species,new_taxa=not {a.species,b.species}&SEEDS,
                                 low=lo,high=hi,score=score))
    pd.DataFrame(rows).to_csv(HERE/"iwokrama_interval_pairs.csv",index=False,float_format="%.9g")
    out=[]
    for diet in [100,50]:
        df=roster(diet).dropna(subset=["height"])
        cov=kernel(df,df,phylogeny(),"interaction")+np.diag(df.noise)
        factor=cho_factor(cov,lower=True)
        terms={"log_AR":df.x,"canopy":df.z,"AR_by_canopy":df.x*df.z}
        for name,values in terms.items():
            cross=.25*values
            m=cross@cho_solve(factor,df.y)
            sd=np.sqrt(.25-cross@cho_solve(factor,cross))
            out.append(dict(diet=diet,term=name,posterior_mean=m,lower=m-1.96*sd,upper=m+1.96*sd,
                            forests=df.forest.nunique(),species=df.species.nunique(),forest_species=len(df)))
    pd.DataFrame(out).to_csv(HERE/"conditional_coefficients.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    main()
