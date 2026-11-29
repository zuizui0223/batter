"""Equal-species decomposition for two fixed regions; see DESIGN.md.

Process archived joint coefficient draws. Only aggregate estimates/intervals are
written. Independent products are a numerical integration over two empirical
resampling distributions and are not treated as independent new samples.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "inputs"


def centered(x):
    return x - np.mean(x, axis=-1, keepdims=True)


def square(x):
    return np.sum(x * x, axis=-1) / (x.shape[-1]-1)


def estimate(europe, north):
    mean = square((europe+north)/2)
    interaction = square((north-europe)/2)
    total = mean+interaction
    concordance = mean-interaction
    assert np.isclose(total, (square(europe)+square(north))/2)
    assert np.isclose(concordance, np.dot(europe,north)/(len(north)-1))
    return np.array([mean, interaction, total, concordance])


def read_draws(path, domain, scheme, names):
    rows = pd.read_csv(path / f"{domain}_{scheme}_draws.csv")
    values = rows[names]
    assert not (values.isna().any(axis=1) & ~values.isna().all(axis=1)).any()
    assert rows.draw.is_unique and len(rows) == 999
    draws = centered(values.dropna().to_numpy())
    assert np.isfinite(draws).all()
    cov = pd.read_csv(path / f"{domain}_{scheme}_cov.csv", index_col=0).loc[names, names].to_numpy()
    cov_replay = np.cov(draws.T)
    assert np.allclose(cov_replay,cov,atol=1e-12,rtol=1e-8)
    return draws, np.trace(cov_replay)/(len(names)-1)


def cross_product(e,n):
    return e @ n.T / (e.shape[1]-1)


def products(e, n, be, bn, raw):
    original_errors_e = be - e
    original_errors_n = bn - n
    # Centered shocks support a secondary parametric-style perturbation diagnostic
    # without folding the conditional bootstrap mean bias into the quadratics.
    northern = n + bn - bn.mean(axis=0)
    europe = e + be - be.mean(axis=0)
    norm_radius_squared = []
    raw_moments = []
    for start in range(0,len(europe),32):
        sl = slice(start, start+32)
        eu, ev = europe[sl], original_errors_e[sl]
        ne = original_errors_n
        radius = (square(ev)[:,None] + square(ne)[None,:] + 2*abs(cross_product(ev,ne))) / 4
        norm_radius_squared.append(radius.ravel())
        total = (square(eu)[:,None] + square(northern)[None,:]) / 2
        concordance = cross_product(eu,northern)
        mean, interaction = (total+concordance)/2, (total-concordance)/2
        raw_moments.append(np.column_stack([mean.ravel(),interaction.ravel(),total.ravel(),concordance.ravel()]))
    radius = np.sqrt(np.quantile(np.concatenate(norm_radius_squared),.95))
    moment = np.concatenate(raw_moments)
    # E(T* - correction) approximates the plug-in T for the centered shocks;
    # centering on the Cartesian mean also removes the ddof=0-to-1 discrepancy.
    expectation = moment.mean(axis=0)
    errors = moment - expectation
    assert np.isclose(expectation[3],raw[3],atol=1e-11)
    return radius, np.quantile(errors,[.025,.975],axis=0)


def norm_bounds(point, radius):
    distance = np.sqrt(point)
    return (float(max(distance-radius,0)**2),float((distance+radius)**2))


def summarize(path, roster, scheme):
    points = pd.read_csv(path/"points.csv")
    names = list(points.species)
    e,n = (centered(points[domain].to_numpy()) for domain in ["europe","north"])
    be, ve = read_draws(path,"europe",scheme,names)
    bn, vn = read_draws(path,"north",scheme,names)
    raw = estimate(e,n)
    bias = (ve+vn)/4
    adjusted = raw - np.array([bias,bias,2*bias,0.])
    assert np.isclose(adjusted[0]-adjusted[1], adjusted[3])
    assert np.isclose(adjusted[2],adjusted[0]+adjusted[1])
    fraction = (adjusted[1]/adjusted[2] if min(adjusted[:2])>=0 and adjusted[2]>0 else None)
    radius, errors = products(e,n,be,bn,raw)
    mb = norm_bounds(raw[0],radius)
    db = norm_bounds(raw[1],radius)
    share_bounds = [db[0]/(db[0]+mb[1]),db[1]/(db[1]+mb[0])]
    cn_bounds = [mb[0]-db[1],mb[1]-db[0]]
    assert cn_bounds[0] <= raw[3] <= cn_bounds[1]
    measures = ["M", "D", "T", "C"]
    return {"roster":roster,"K":len(names),"scheme":scheme,"species":names,
        "draws_europe":len(be),"draws_north":len(bn),
        "raw":dict(zip(measures,raw)), "adjusted":dict(zip(measures,adjusted)),
        "trace_bias_per_component":bias,
        "regional_raw_variance":{"europe":square(e),"north":square(n)},
        "regional_variance_noise":{"europe":ve,"north":vn},
        "regional_slope_pearson":float(np.corrcoef(e,n)[0,1]),
        "fraction_D_raw":raw[1]/raw[2],"fraction_D_adjusted":fraction,
        "joint_RMS_error_radius":radius,
        "joint_norm_bounds":{"M":mb,"D":db,"T":[mb[0]+db[0],mb[1]+db[1]],
                             "C":cn_bounds,"D/T":share_bounds},
        "diagnostic_pointwise_basic_intervals":{
            label:[adjusted[j]-errors[1,j],adjusted[j]-errors[0,j]] for j,label in enumerate(measures)},
        }


def main():
    results = [summarize(folder, label, scheme)
               for folder,label in [(INPUT,"common10"),(INPUT/"core","support9"),
                                   (INPUT.parent/"refit8","posthoc-refit8"),
                                   (INPUT.parent/"refit7","posthoc-refit7")]
               for scheme in ["block","provider"]]
    (HERE/"moments.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    table = []
    for v in results:
        row={k:v[k] for k in ("roster","K","scheme","draws_europe","draws_north","trace_bias_per_component",
                            "regional_slope_pearson","fraction_D_raw","fraction_D_adjusted","joint_RMS_error_radius")}
        for mode in ("raw","adjusted"):
            row.update({f"{mode}_{k}":x for k,x in v[mode].items()})
        for measure, name in [("M","M"),("D","D"),("C","C"),("D/T","fraction_D")]:
            row[name+"_joint_lower"],row[name+"_joint_upper"]=v["joint_norm_bounds"][measure]
        row["C_diagnostic_lower"],row["C_diagnostic_upper"]=v["diagnostic_pointwise_basic_intervals"]["C"]
        table.append(row)
    df=pd.DataFrame(table)
    df.to_csv(HERE/"summary.csv",index=False)
    print(df.to_string(index=False))


if __name__=="__main__":
    main()
