"""Read back all map masks and verify selected overlaps by conditioning on logit difference."""
import numpy as np
from netCDF4 import Dataset
from scipy.special import expit, roots_hermitenorm, roots_legendre
from threadpoolctl import threadpool_limits

from atlas import FOCAL, hull
from common import ATLANTIC, OUT, fits, inputs


def integrate(a,b,v,w,c):
    # Split the normal difference at zero to integrate the absolute value smoothly.
    mean = a-b
    sd = np.sqrt(v+w-2*c)
    cutoff = np.clip(-mean/sd,-10,10)
    t,wt = roots_legendre(64)
    h,wh = roots_hermitenorm(80)
    wh /= np.sqrt(2*np.pi)
    total = 0.
    for lo,hi in [(-10,cutoff),(cutoff,10)]:
        z = (lo+hi)/2+(hi-lo)*t/2
        difference = mean+sd*z
        slope = (v-c)/sd
        A = (a+slope*z)[:,None]+np.sqrt(v-slope*slope)*h
        conditional = np.abs(expit(A)-expit(A-difference[:,None]))@wh
        total += (hi-lo)/2*wt@(conditional*np.exp(-z*z/2)/np.sqrt(2*np.pi))
    return 1-total


def main():
    panel,k = inputs()
    atl = panel[panel.forest.isin(ATLANTIC)]
    base = fits(atl,k)[1]
    species = panel.drop_duplicates("species").set_index("species")[["tip","log_AR","log_PF"]]
    ref = species.loc[sorted(atl.species.unique())]
    focal = species.loc[FOCAL]
    max_diff = 0.
    comparisons = 0
    with Dataset(OUT/"local_layers.nc") as ds:
        horizontal = ds["horizontal_suitability"][:]
        points = np.column_stack([ds[v][:] for v in ["canopy","profile"]])
        assert np.array_equal(ds["inside_atlantic"][:],hull(atl,points))
        for ix,donor in enumerate(ds["donor"][:]):
            train = panel[panel.forest.isin(ATLANTIC|{donor})]
            full = fits(train,k)[1]
            domain = hull(train,points)
            shift = ds["mean_logit_shift"][ix]
            assert np.array_equal(np.ma.getmaskarray(shift),~domain)
            mask = np.ma.getmaskarray(horizontal)|~domain
            q = ds["median_upper_fraction"][ix]
            layers = ds["relative_suitability"][ix]
            assert np.array_equal(np.ma.getmaskarray(q),mask) and np.ma.max(abs(layers.sum(axis=1)-horizontal))<1.3e-7
            assert np.array_equal(np.ma.getmaskarray(layers),np.broadcast_to(mask[:,None,:],layers.shape))
            for j in [1,2]:
                overlap = ds["expected_overlap"][ix,j-1]
                delta = ds["overlap_change_from_atlantic"][ix,j-1]
                assert np.array_equal(np.ma.getmaskarray(overlap),mask[0]|mask[j])
                assert np.array_equal(np.ma.getmaskarray(delta),mask[0]|mask[j])
                assert 0<=overlap.min()<=overlap.max()<=1
                ids = np.flatnonzero(~(mask[0]|mask[j]))
                for i in ids[np.linspace(0,len(ids)-1,7,dtype=int)]:
                    h,u = points[i]
                    reference = ref.assign(canopy=h,profile=u)
                    correction = (full(reference)-base(reference)).mean()
                    mean,cov = base(focal.assign(canopy=h,profile=u),joint=True)
                    assert abs(correction-shift[i])<1e-6
                    assert np.allclose(q[[0,j],i],expit(mean[[0,j]]+correction),atol=1e-7)
                    args = (cov[0,0],cov[j,j],cov[0,j])
                    D0 = integrate(mean[0],mean[j],*args)
                    D1 = integrate(mean[0]+correction,mean[j]+correction,*args)
                    max_diff = max(max_diff,abs(overlap[i]-D1),abs(delta[i]-(D1-D0)))
                    comparisons += 1
    assert max_diff<2e-5
    print(f"All 8 scenario masks and layer sums verified; {comparisons} pair-cell values independently integrated, max error {max_diff:.3g}.")


if __name__=="__main__":
    with threadpool_limits(1):
        main()
