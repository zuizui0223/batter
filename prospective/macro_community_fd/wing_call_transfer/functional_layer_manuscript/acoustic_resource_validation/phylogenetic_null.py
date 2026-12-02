"""Post-inspection conditional BM simulation. A simulated species keeps its draw across holdouts."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from transfer import data,target_rows,layers,evaluate

HERE=Path(__file__).resolve().parent
DRAWS=399


def conditional_calls(train,test,latent,cov):
    """Fit the trait generator on unique donor species without using layer counts."""
    donors=train.drop_duplicates("species").sort_values("tip")
    pred=["log_adult_mass_g",*layers.FLIGHT]
    mean=donors[pred].mean()
    sd=donors[pred].std(ddof=0).replace(0,1)
    target_center=donors[layers.VOICE].mean()
    target_scale=donors[layers.VOICE].std(ddof=0).replace(0,1)
    def design(df):
        return np.column_stack([np.ones(len(df)),(df[pred]-mean)/sd])
    indices=donors.tip.astype(int).to_numpy()
    L=np.linalg.cholesky(cov[np.ix_(indices,indices)])
    x=solve_triangular(L,design(donors),lower=True)
    y=solve_triangular(L,((donors[layers.VOICE]-target_center)/target_scale).to_numpy(),lower=True)
    slopes=np.linalg.solve(x.T@x+np.diag([0,1,1,1]),x.T@y)
    residual=y-x@slopes
    S=residual.T@residual/len(donors)
    # Small fixed diagonal component keeps all three conditional traits variable with sparse donors.
    R=np.linalg.cholesky(.95*S+.05*np.eye(3))
    def generated(df):
        noise=latent[:,df.tip.astype(int).to_numpy(),:]@R.T
        return target_center.to_numpy()+(design(df)@slopes+noise)*target_scale.to_numpy()
    return generated(train),generated(test)


def run():
    rows,cov=data()
    rows=rows[rows.method.eq("acoustic")].copy().assign(unit="count")
    ext=next(target_rows(rows))
    assert ext.forest.iat[0]=="Apennines"
    required=["tip","log_adult_mass_g",*layers.FLIGHT,*layers.VOICE]
    rng=np.random.default_rng(20261202)
    latent=np.linalg.cholesky(cov)@rng.normal(size=(DRAWS,len(cov),3))
    output=[]
    for target in [g for _,g in rows.groupby("forest")]+[ext]:
        name=target.forest.iat[0]
        for cutoff in [5,10]:
            test=target[target.high+target.low>=cutoff].dropna(subset=required).sort_values("species").copy()
            train=rows[(rows.source=="core")&(rows.forest!=name)&(~rows.species.isin(test.species))&
                       (rows.high+rows.low>=cutoff)].dropna(subset=required).sort_values(["forest","species"]).copy()
            if len(test)<2 or train.species.nunique()<3 or train.forest.nunique()<2:
                continue
            assert not set(test.species)&set(train.species)
            base=evaluate(test,layers.fitted(train,"ecology",layers.FLIGHT,cov)(test))
            fake_train,fake_test=conditional_calls(train,test,latent,cov)
            for draw in range(-1,DRAWS):
                if draw>=0:
                    train.loc[:,layers.VOICE]=fake_train[draw]
                    test.loc[:,layers.VOICE]=fake_test[draw]
                eta=layers.fitted(train,"ecology",layers.FLIGHT+layers.VOICE,cov)(test)
                m=evaluate(test,eta)
                output.append(dict(source=target.source.iat[0],forest=name,cutoff=cutoff,draw=draw,
                    **{k:base[k]-m[k] for k in ["gap_mae","logloss","mean_bias_sq","centered_mse"]}))
    d=pd.DataFrame(output)
    stats=[]
    for (source,cutoff),g in d.groupby(["source","cutoff"]):
        means=g.groupby("draw")[["gap_mae","logloss","mean_bias_sq","centered_mse"]].mean()
        for metric,col in means.items():
            obs=col.loc[-1]; sims=col.drop(-1)
            stats.append(dict(source=source,cutoff=cutoff,metric=metric,forests=g.forest.nunique(),draws=len(sims),
                observed_gain=obs,sim_mean=sims.mean(),sim_lower=sims.quantile(.025),sim_upper=sims.quantile(.975),
                tail_fraction=(1+(sims>=obs).sum())/(1+len(sims))))
    pd.DataFrame(stats).to_csv(HERE/"conditional_null.csv",index=False,float_format="%.10g")
    means=d.groupby(["source","cutoff","draw"],as_index=False)[["gap_mae","logloss","mean_bias_sq","centered_mse"]].mean()
    means.to_csv(HERE/"conditional_null_draws.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    run()
