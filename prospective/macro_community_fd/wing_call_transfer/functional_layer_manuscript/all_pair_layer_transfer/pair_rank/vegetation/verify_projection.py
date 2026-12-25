"""Check site profiles, fit a scalar contrast independently, and reopen the complete new map."""
import numpy as np
import pandas as pd
from netCDF4 import Dataset
from threadpoolctl import threadpool_limits

from profiles import BASE, OUT, write
from structure_sdm import training
from validate_profiles import EXTERNAL


def sources():
    survey = pd.read_csv(OUT/"sites.csv").set_index("forest")
    strata = pd.read_csv(OUT/"source_cells.csv.gz")
    assert not strata.duplicated(["row","col","lower_m","forest"]).any()
    for forest,s in survey.iterrows():
        v = strata[strata.forest == forest]
        assert len(v) == 16*s.complete_in_3x3
        for mode,sub in [("profile",v[(v.dr==0)&(v.dc==0)]),("neighborhood",v)]:
            if sub.empty or (mode=="neighborhood" and s.complete_in_3x3<3):
                assert pd.isna(s[mode])
                continue
            lo = sub[sub.upper_m<=10].pavd.sum()
            hi = sub[sub.lower_m.between(15,20)].pavd.sum()
            assert abs((hi-lo)/(hi+lo)-s[mode])<1e-10


def slopes_and_checks():
    panel,K = training()
    d = pd.read_csv(OUT/"full_trait_predictions.csv.gz").query("scenario=='all_traits' and model=='call_interaction'")
    out,err = [],[]
    choices = [("all",set()),("five_together",EXTERNAL)] + [(f,{f}) for f in sorted(panel.forest.unique())]
    for fold,held in choices:
        train = panel[~panel.forest.isin(held)]
        tip = train.tip.to_numpy()
        q = K[np.ix_(tip,tip)]
        same = np.equal.outer(train.forest.to_numpy(),train.forest.to_numpy())
        z = (train.canopy.to_numpy()-25)/5
        env = train.drop_duplicates("forest").profile
        cent,scale = env.mean(),env.std(ddof=0)
        u = (train.profile.to_numpy()-cent)/scale
        cols = ["log_AR","log_PF"]
        traits = train.drop_duplicates("species")[cols]
        mu,sig = traits.mean(),traits.std(ddof=0).replace(0,1.)
        t = ((train[cols]-mu)/sig).to_numpy()
        x = t[:,1]*u
        V = 9+1.5*q+same+.5*(same & np.equal.outer(tip,tip))+np.diag(train.v)
        V += .25*((1+q)*(np.outer(z,z)+np.outer(u,u))+(t@t.T)*(1+np.outer(z,z))+np.outer(x,x))
        alpha = np.linalg.solve(V,train.y)
        beta = .25*x@alpha
        sd = np.sqrt(.25-.25**2*x@np.linalg.solve(V,x))
        out.append((fold,len(env),beta,sd,beta-1.959964*sd,beta+1.959964*sd))
        cases = d[(d.holdout=="five_together") if fold=="five_together" else ((d.holdout=="one_forest") & (d.forest==fold))]
        for forest,g in cases.groupby("forest"):
            te = panel[panel.forest==forest].drop_duplicates("species").set_index("species")
            tz,tu = (te.canopy.iat[0]-25)/5,(te.profile.iat[0]-cent)/scale
            for r in g.sample(min(2,len(g)),random_state=104).itertuples():
                a,b = te.loc[r.a],te.loc[r.b]
                i,j = int(a.tip),int(b.tip)
                diff = ((b[cols].astype(float)-a[cols].astype(float))/sig).to_numpy()
                xy = (1.5+.25*(tz*z+tu*u))*(K[j,tip]-K[i,tip])
                xy += .25*((t@diff)*(1+tz*z) + diff[1]*tu*x)
                prior = 1+2*(1-K[i,j])*(1.5+.25*(tz**2+tu**2))
                prior += .25*((diff@diff)*(1+tz**2)+(diff[1]*tu)**2)
                err += [abs(xy@alpha-r.log_odds),abs(np.sqrt(prior-xy@np.linalg.solve(V,xy))-r.sd)]
    write(pd.DataFrame(out,columns="training_split forests beta sd lo95 hi95".split()),"frequency_slope.csv")
    assert max(err)<1e-8
    print("Scalar contrasts, max abs error:",max(err))


def check_map():
    with Dataset(OUT/"structure_layer_sdm.nc") as ds, Dataset(BASE/"bat_layer_sdm.nc") as old:
        s = list(ds["species"][:])
        i = [list(old["species"][:]).index(k) for k in s]
        r,c = ds["parent_row"][:].data,ds["parent_col"][:].data
        expected = old["horizontal_suitability"][:][i][:,r,c]
        h = ds["horizontal_suitability"][:]
        q = ds["median_upper_fraction"][:]
        cube = ds["relative_suitability"][:]
        for var in [h,q,cube[:,0],cube[:,1]]:
            assert np.array_equal(np.ma.getmaskarray(var),np.ma.getmaskarray(expected))
        assert np.ma.max(abs(expected-h))==0 and np.ma.max(abs(cube.sum(axis=1)-h))<1e-7
        assert ((q>=0)&(q<=1)).all() and np.ma.max(abs(cube[:,1]-h*q))<1e-7
        for n,(a,b) in enumerate(zip(ds["pair_a"][:],ds["pair_b"][:])):
            p = ds["p_a_higher"][n]
            delta = q[s.index(a)]-q[s.index(b)]
            assert np.array_equal(np.ma.getmaskarray(p),np.ma.getmaskarray(delta))
            assert ((p>=0)&(p<=1)).all() and ((p-.5)*delta>=-1e-8).all()
        print("Mapped species:",[name for name,n in zip(s,h.count(axis=1)) if n==0],"missing;",h.count(),"species-cells")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        sources()
        slopes_and_checks()
        check_map()
