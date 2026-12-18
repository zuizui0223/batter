"""Shared-record reference distributions for wing–history discordance.

Run from v43/reversals, or give the path to that directory as argument.
Each draw reconstructs all histories, then reselects discordant cases.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

BASE = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
sys.path[:0] = [str(BASE.parent / "wing_distance"), str(BASE.parent)]
from records import records, panels, forest, KEY
from sampler import draw

B, SEED = 19999, 2026121811


def grouped(values, ids):
    """Sum columns for repeated observations, separately for each draw."""
    width = ids.max()+1
    keys = ids[None,:] + np.arange(len(values))[:,None]*width
    counts = np.bincount(keys.ravel(), weights=values.ravel(), minlength=len(values)*width)
    return counts.reshape(len(values),width)


def wls(gap, design, y, wt):
    """Vectorized regressions with the same static covariates and draw-specific gaps."""
    # One gap column varies across draws, the other columns in design are constant.
    n,d = len(gap),1+design.shape[1]
    G = np.empty((n,d,d))
    G[:,0,0] = (gap*gap*wt).sum(axis=1)
    G[:,0,1:] = G[:,1:,0] = (gap*wt)@design
    squares = (design[:,:,None]*design[:,None,:]).reshape(len(design),-1)
    G[:,1:,1:] = (wt@squares).reshape(n,d-1,d-1)
    b = np.column_stack([(gap*wt*y).sum(axis=1),(wt*y)@design])
    return np.linalg.solve(G,b[:,:,None])[:,:,0]


class Rebuild:
    def __init__(self,x):
        p = panels(x)
        t = forest(p)
        assert len(t)==757
        f = pd.MultiIndex.from_frame(t[KEY+["target"]])
        rows = f.get_indexer(pd.MultiIndex.from_frame(p[KEY+["target"]]))
        self.i,self.j = p.loc[rows>=0,["i","j"]].to_numpy().T
        self.rows = rows[rows>=0]
        self.k = t.panels.to_numpy()
        self.ix = t.groupby(KEY).ngroup().to_numpy()
        self.m = np.bincount(self.ix)[self.ix]
        self.d = t.D.to_numpy()
        self.n = x.n.to_numpy(dtype=np.int64)
        self.r = x.r.to_numpy()
        assert np.array_equal(np.bincount(self.rows),self.k)
        assert len(np.unique(self.ix))==287 and np.all(self.m>=2) and np.all(self.d!=0)
        # Precision proxy: add inverse counts for two focal species. Variance
        # terms for k equally weighted panels scale as sum(v_panel) / k^2.
        pv = 1/self.n[self.i] + 1/self.n[self.j]
        tv = np.bincount(self.rows,weights=pv)/self.k**2
        hv = (np.bincount(self.ix,weights=tv)[self.ix]-tv)/(self.m-1)**2
        self.design = np.column_stack([np.abs(self.d)/.1,np.ones(len(t)),
                                       -np.log2(hv),-np.log2(tv)])
        ref = pd.read_csv(BASE.parent/"wing_distance/results/forecasts.csv")
        assert ref[KEY+["target"]].equals(t[KEY+["target"]])
        self.ref = ref
        guild=pd.read_csv(BASE/"inputs/guild.csv").drop_duplicates("sp").set_index("sp").detail
        assert t.a.map(guild).notna().all() and t.b.map(guild).notna().all()
        self.diff=(t.a.map(guild)!=t.b.map(guild)).to_numpy().astype(float)
        self.fruit=(t.a.map(guild).eq("fruit")&t.b.map(guild).eq("fruit")).to_numpy().astype(float)

    def stats(self,u,counts,check=False):
        if counts:
            y = 100*u/(u+(self.n-u)*self.r)
            cross = u[:,self.i]*self.n[self.j]-u[:,self.j]*self.n[self.i]
            sign = np.sign(cross)
        else:
            y = u
            sign = np.sign(np.round(y[:,self.i]-y[:,self.j],10))
        diff = y[:,self.i]-y[:,self.j]
        gaps = grouped(diff,self.rows)/self.k
        s = grouped(sign,self.rows)/self.k
        history = (grouped(gaps,self.ix)[:,self.ix]-gaps)/(self.m-1)
        history[np.abs(history)<25e-12] = 0.
        opposed = history*self.d<0
        wt = opposed/self.m
        score = 50*(1+np.sign(self.d)*s)
        if check:
            np.testing.assert_allclose(history[0],25*self.ref.X,atol=1e-8)
            np.testing.assert_allclose(s[0],self.ref.s,atol=1e-8)
            np.testing.assert_array_equal(opposed[0],self.ref.directions.eq("opposed"))
            np.testing.assert_allclose(score[0],self.ref.score_wing,atol=1e-8)
            assert opposed.sum()==162
        size = opposed.sum(axis=1)
        assert np.all(size>0)
        # Positive slopes indicate more reversals towards the wing prediction.
        g = abs(history)/10
        basic = wls(g,self.design[:,:2],score,wt)
        ext = wls(g,self.design,score,wt)
        if check:
            for design,beta in [(self.design[:,:2],basic),(self.design,ext)]:
                root = np.sqrt(wt[0])
                value = np.linalg.lstsq(np.column_stack([g[0],design])*root[:,None],score[0]*root,rcond=None)[0]
                np.testing.assert_allclose(beta[0],value,atol=1e-8)
        def contrast(indicator):
            group=wt*indicator
            group2=wt*(1-indicator)
            return (group*score).sum(axis=1)/group.sum(axis=1)-(group2*score).sum(axis=1)/group2.sum(axis=1)
        guild=wls(g,np.column_stack([self.design,self.diff]),score,wt)
        return pd.DataFrame(dict(
            different_minus_same=contrast(self.diff),different_adjusted=guild[:,-1],
            others_minus_fruit=contrast(1-self.fruit),
            opposed=size, pairs=(grouped(opposed,self.ix)>0).sum(axis=1),
            reverse=((score>50)&opposed).sum(axis=1), equal=((score==50)&opposed).sum(axis=1),
            retained=((score<50)&opposed).sum(axis=1),
            raw_score=(opposed*score).sum(axis=1)/size,
            weighted_score=(wt*score).sum(axis=1)/wt.sum(axis=1),
            history_10pp=basic[:,0], digit_0_1=basic[:,1],
            adjusted_history_10pp=ext[:,0], adjusted_digit_0_1=ext[:,1],
            donor_precision_doubling=ext[:,3], target_precision_doubling=ext[:,4]))


def simulate(x,counts):
    if counts:
        return draw(x.n,x.U,x.r,x.name,B,SEED)
    rng = np.random.default_rng(SEED+1)
    y = np.tile(x.y.to_numpy(),(B,1))
    for _,species in x.groupby("name"):
        y[:,species.index] = rng.permuted(y[:,species.index],axis=1)
    return y


def main():
    x = records()
    rebuild = Rebuild(x)
    observed = rebuild.stats(x.U.to_numpy()[None,:],True,True).iloc[0]
    np.testing.assert_allclose(observed,rebuild.stats(x.y.to_numpy()[None,:],False,True).iloc[0])
    rows = []
    for model in ("fixed_odds","within_species"):
        counts = model=="fixed_odds"
        sim = simulate(x,counts)
        stats = pd.concat([rebuild.stats(sim[i:i+128],counts) for i in range(0,B,128)],ignore_index=True)
        assert np.isfinite(stats.to_numpy()).all() and len(stats)==B
        assert stats.opposed.eq(stats.reverse+stats.equal+stats.retained).all()
        for col,val in observed.items():
            z = stats[col]
            lo = (1+(z<=val+1e-9).sum())/(B+1)
            hi = (1+(z>=val-1e-9).sum())/(B+1)
            rows.append(dict(model=model,stat=col,draws=B,observed=val,expected=z.mean(),
                             q025=z.quantile(.025),q975=z.quantile(.975),
                             lower=lo,upper=hi,two_sided=min(1.,2*min(lo,hi))))
    result = pd.DataFrame(rows)
    print(result.round(5).to_string(index=False))
    result.to_csv(OUT/"noise.csv",index=False,float_format="%.12g",lineterminator="\n")


if __name__=="__main__":
    main()
