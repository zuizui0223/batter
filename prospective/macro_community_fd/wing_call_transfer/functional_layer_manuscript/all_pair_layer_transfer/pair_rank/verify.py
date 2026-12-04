"""Check rank probabilities against independently integrated tables and the original atlas."""
import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.integrate import quad_vec
from scipy.special import ndtr, ndtri, expit, logit
from threadpoolctl import threadpool_limits

from rank_forecast import BASE, OUT, EXTERNAL, inputs, sample


def table_check(row, field):
    frame = field[(field.forest == row.forest) & (field.condition == row.condition)].set_index("species")
    a, b = frame.loc[row.a], frame.loc[row.b]
    na, nb, upper, seen = map(int, (a.records, b.records, a.high+b.high, b.high))
    x = np.arange(max(0, upper-na), min(nb, upper)+1)
    step = x[:-1]
    # Adjacent weights of Fisher's conditional table; independent of factorial code in production.
    ratio = ((nb-step)*(upper-step))/((step+1)*(na-upper+step+1))
    offset = np.r_[0., np.cumsum(np.log(ratio))]
    def probs(effect):
        u = offset + x*effect
        e = np.exp(u-u.max())
        return e/e.sum()
    def weighted(z):
        return probs(row.log_odds_b_minus_a + row.sd*z)*np.exp(-z*z/2)/np.sqrt(2*np.pi)
    mass = quad_vec(weighted, -9, 9, epsabs=2e-12, epsrel=2e-12)[0]
    side = np.sign(x*(na+nb)-upper*nb)
    rank_prob = np.array([mass[side==s].sum() for s in [-1,0,1]])
    saved = np.array([row.p_record_a_upper, row.p_record_tie, row.p_record_b_upper])
    gain = np.log(mass[seen-x[0]]/probs(0)[seen-x[0]])/(na+nb)
    return max(np.max(np.abs(rank_prob-saved)), abs(gain-row.table_gain))


def validate_maps():
    report = pd.read_csv(BASE/"map_pair_overlap.csv.gz")
    with Dataset(OUT/"pair_rank_sdm.nc") as m, Dataset(BASE/"bat_layer_sdm.nc") as atlas:
        species = list(atlas["species"][:])
        a = np.array([species.index(s) for s in m["species_a"][:]])
        b = np.array([species.index(s) for s in m["species_b"][:]])
        assert list(m["species_a"][:]) == report.a.tolist() and list(m["species_b"][:]) == report.b.tolist()
        rows, cols = m["grid_y"][:].data, m["grid_x"][:].data
        # Numpy advanced indexing here pairs each row with its column.
        H = atlas["horizontal_suitability"][:][:,rows,cols]
        valid = ~np.ma.getmaskarray(H)
        common = valid[a] & valid[b]
        assert np.array_equal(common.sum(axis=1), report.shared_cells.to_numpy())
        assert len(rows) == len(set(zip(rows,cols))) == 619
        assert np.allclose(m["lat"][:],atlas["lat"][:][rows,cols])
        assert np.allclose(m["lon"][:],atlas["lon"][:][rows,cols])
        sign = m["reference_sign_b_minus_a"][:].data
        for mi in range(2):
            p, d, lo, hi, reverse, gap = [m[k][mi,:] for k in
                ["p_b_higher","log_odds_difference","log_odds_lo95","log_odds_hi95","p_reverse","mean_gap_pp"]]
            assert np.array_equal(np.ma.getmaskarray(reverse), ~(common & (sign[:,None]!=0)))
            for value in [p,d,lo,hi,gap]:
                assert np.array_equal(np.ma.getmaskarray(value), ~common)
            assert ((p>=0)&(p<=1)&(lo<=d)&(d<=hi)&(abs(gap)<=100)).all()
            sd = (hi.astype(float)-lo)/(2*ndtri(.975))
            assert np.ma.max(abs(ndtr(d/sd)-p)) < 2e-7
            assert np.ma.max(abs(np.ma.where(sign[:,None]>0,1-p,p)-reverse)) < 2e-7
            # The previous atlas stores median upper fraction; its logit contrast equals our d.
            z = atlas["relative_suitability"][mi,:,1][:,rows,cols]
            logits = logit(z.astype(float)/H)
            assert np.ma.max(abs((logits[b]-logits[a])-d)) < 2e-5
        return common.sum()


def validate_joint_contrasts(cases, roster, kernel):
    # Condition a scalar pair contrast directly; shared intercepts cancel without constructing
    # a matrix of posterior predictions for test species.
    for (site, split, model), group in cases.groupby(["forest","holdout","model"]):
        train = roster[~roster.forest.isin(EXTERNAL if split=="five_together" else {site})]
        tips = train.tip.to_numpy()
        names = roster.drop_duplicates("species").set_index("species").tip
        canopy = model.startswith("canopy")
        z = (train.canopy.to_numpy()-25)/5 if canopy else np.zeros(len(train))
        held_z = (roster.loc[roster.forest==site,"canopy"].iloc[0]-25)/5 if canopy else 0.
        same = np.equal.outer(train.forest.to_numpy(), train.forest.to_numpy())
        k = kernel[np.ix_(tips,tips)]
        v = (9 + 1.5*k + same + .5*(same & np.equal.outer(tips,tips)) +
             .25*(1+k)*np.outer(z,z) + np.diag(train.v))
        for row in group.itertuples():
            a,b = names[row.a],names[row.b]
            cross = (1.5+.25*held_z*z)*(kernel[b,tips]-kernel[a,tips])
            dual = np.linalg.solve(v,cross)
            expected = ((1.5+.25*held_z**2)*2*(1-kernel[a,b]) + 1) - cross@dual
            assert np.isclose(np.sqrt(expected),row.sd,rtol=1e-8)
            assert np.isclose(train.y@dual,row.log_odds_b_minus_a,atol=1e-8)


def main():
    field, kernel = inputs()
    held = pd.read_csv(OUT/"held_predictions.csv.gz")
    mask = held.model.str.endswith("_forest")
    assert np.allclose(held[["p_record_a_upper","p_record_tie","p_record_b_upper"]].sum(axis=1), 1.)
    assert np.allclose(held.loc[mask, "p_latent_b_upper"],
                       ndtr(held.loc[mask, "log_odds_b_minus_a"]/held.loc[mask,"sd"]))
    assert held.loc[held.donor_sign==0,"p_record_reverse"].isna().all()
    assert np.allclose(held.query("donor_sign==1").p_record_reverse, held.query("donor_sign==1").p_record_a_upper)
    assert np.allclose(held.query("donor_sign==-1").p_record_reverse, held.query("donor_sign==-1").p_record_b_upper)
    roster = sample(field,5)
    keys = ["forest","condition"]
    cases = held[mask & held.cutoff.eq(5)].copy()
    for member in ["a","b"]:
        counts = roster[keys+["species","records"]].rename(columns={"species":member,"records":"n_"+member})
        cases = cases.merge(counts, on=keys+[member], validate="many_to_one")
    difficult = cases.sort_values(["n_a","n_b"],ascending=False).head(6)
    cases = pd.concat([difficult, cases.sample(12, random_state=104)])
    validate_joint_contrasts(cases,roster,kernel)
    error = max(table_check(r,field) for r in cases.itertuples())
    assert error < 2e-7, error
    print(f"{len(cases)} independent adaptive row checks, max error {error:.3g}; "
          f"{validate_maps():,} supported pair cells for each fitted model.")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
