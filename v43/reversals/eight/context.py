"""Evidence for environmental and community differences; held-out forests.
Never use selected reversal status to fit or tune a predictor."""
from pathlib import Path
from itertools import product
import sys
import pandas as pd
import numpy as np
from changes import eight,save,OUT,HERE,IN
sys.path.insert(0,str(HERE.parent))
from features import prepare,table,records,background,environment,DATA,PRE,KEY
from models import fit,scores,model_scores

def assemble():
    pool=prepare()
    x=records()
    bg=background(x)
    lookup=pd.read_csv(PRE/"inputs/coverage.csv").set_index("taxon_key").canonical.to_dict()
    guild=pd.read_csv(HERE.parent/"inputs/guild.csv").drop_duplicates("sp").set_index("sp").detail
    g=pd.read_csv(DATA/"capture.csv")
    g["name"]=g.sp.replace(lookup)
    assert not g.duplicated(["panel","name"]).any()
    g["y"]=100*g.U/(g.U+g.r*g.L)
    for c in ["U","L","y"]:
        assert np.isfinite(g[c]).all()
    y=g.pivot(index="panel",columns="name",values="y")
    id_by_pair={frozenset([r.high,r.low]):r for r in eight().itertuples()}
    assert len(id_by_pair)==8
    foot=pd.read_csv(IN/"footprints.csv")
    cols=["heterogeneity","pgap","gap","low"]
    layers=environment()[2][["centroid","canopy"]]
    profiles=foot[foot.scenario=="primary"].set_index("forest")[cols].join(layers,how="outer")
    cases_by_panel=x.groupby("name").panel.agg(set).to_dict()
    qspecies=bg.columns
    groups=guild.reindex(qspecies)
    grp={k:(groups==v).to_numpy() for k,v in guild.dropna().items()}
    idx=dict(zip(qspecies,range(len(qspecies))))
    bgt=bg.T.to_dict("list")
    bt={k:np.array(v) for k,v in bgt.items()}
    known=groups.notna().to_numpy()
    rows=[]
    details=[]
    peers=[]
    efforts=[]
    for info,sites,attrs,ext in pool:
        a,b=info["larger"],info["smaller"]
        assert a in grp and b in grp
        case=id_by_pair.get(frozenset([a,b]))
        subset=cases_by_panel[a]&cases_by_panel[b]
        obs={f:sorted(p for p in subset if p.split("|")[0]==f) for f in sites}
        def background_row(panel):
            v=bt[panel].copy()
            v[[idx[a],idx[b]]]=0
            v/=v.sum()
            return v
        share={p:background_row(p) for p in subset}
        def meta(p):
            v=share[p]
            return [v[grp[a]].sum(),v[grp[b]].sum(),v[known].sum()]
        panel_bg={f:np.mean([meta(p) for p in obs[f]],axis=0) for f in sites}
        for (f,h),feat in attrs.items():
            va,vb=panel_bg[f],panel_bg[h]
            d=va-vb
            feat["guild_balance"]=(d[0]-d[1])*100
            feat["guild_change"]=np.abs(d[:2]).mean()*100
            delta=profiles.reindex([f,h]).diff().iloc[1]*-1
            for k in cols:
                feat["abs_"+k]=abs(delta[k])
            if not case or f!=case.target:continue
            assert h in case.donors.split("|")
            pairs=list(product(obs[f],obs[h]))
            assert len(pairs)>0
            m=[]
            for p,t in pairs:
                shifts=(y.loc[p]-y.loc[t]).dropna().drop([a,b])
                for s,v in shifts.items():
                    peers.append(dict(case=case.case,target_panel=p,donor_panel=t,other=s,
                                      group=guild.get(s),change=v))
                m.append(shifts.median())
            comp=np.mean([share[p]-share[t] for p,t in pairs],axis=0)
            bc=np.mean([abs(share[p]-share[t]).sum()/2 for p,t in pairs])
            assert abs(bc-feat["bc"])<1.e-10
            for i in np.argsort(-abs(comp),kind="stable"):
                if abs(comp[i])<1.e-10:continue
                details.append(dict(case=case.case,target=f,donor=h,other=qspecies[i],
                        delta_pp=100*comp[i],group=groups.iloc[i]))
            base=dict(case=case.case,target=f,donor=h,known_target=100*va[2],known_donor=100*vb[2],
                      peer_median=np.mean(m),bc=bc,high_group=guild[a],low_group=guild[b],
                      high_bg_change=100*d[0],low_bg_change=100*d[1],leading=qspecies[abs(comp).argmax()],
                      leading_pp=100*comp[abs(comp).argmax()],**delta.to_dict())
            rows.append(base)
            for scenario,v in foot.groupby("scenario"):
                u=v.set_index("forest")
                if h in u.index and f in u.index:
                    dif=u.loc[f,cols].astype(float)-u.loc[h,cols].astype(float)
                    efforts.append(dict(case=case.case,target=f,donor=h,scenario=scenario,
                        n_target=u.at[f,"n"],n_donor=u.at[h,"n"],**dif.to_dict()))
    df=save(sorted(rows,key=lambda r:(r["case"],r["donor"])),"contrasts")
    save(details,"community_species")
    save(peers,"peers")
    save(efforts,"footprints")
    sel=pd.read_csv(OUT/"eight.csv").set_index("case")
    common=df.groupby("case")[["bc","peer_median","high_bg_change","low_bg_change",
           "known_target","known_donor","centroid","canopy"]+cols].agg(lambda v:np.mean(v.to_numpy()))
    common["high_resid"]=sel.high_change-common.peer_median
    common["low_resid"]=sel.low_change-common.peer_median
    print(common.round(3).to_string())
    save(common.reset_index(),"context")
    return pool

def predict(pool):
    z=table(pool)
    num=eight().set_index(KEY+["target"]).case
    assert len(z)==162
    cols=["profile","center_change","canopy","abs_heterogeneity","abs_pgap","abs_gap","abs_low",
          "bc","guild_change","guild_balance"]
    base=["history","wing","age"]
    results=[]
    for f,t in z.groupby("target"):
        u=table(pool,[f])
        assert not (u.target==f).any() and all(f not in d.split("|") for d in u.donors)
        for c in cols:
            v=t.dropna(subset=[c])
            if len(v)==0:continue
            train=u.dropna(subset=[c])
            q=model_scores(v,fit(train,v,base+[c]),fit(train,v,base),c,"forest")
            q["n_train"]=len(train)
            q["value"]=v[c]
            q["case"]=[num.get(k,np.nan) for k in q[KEY+["target"]].itertuples(index=False,name=None)]
            results.append(q)
    preds=pd.concat(results,ignore_index=True)
    assert not preds.duplicated(["a","b","target","model"]).any()
    save(preds,"predictions")
    s=scores(preds)
    obs=pd.read_csv(HERE.parent/"results/cv.csv").query("model=='age_profile' and block=='forest'")
    np.testing.assert_allclose(s[s.model=="profile"].loss,obs.loss,atol=1.e-9)
    save(s,"cv")
    print(s[s.weighting=="original"].round(4).to_string(index=False))
    k=preds.dropna(subset=["case"])
    save(k,"selected_forecasts")
    print(k.pivot(index="case",columns="model",values="p").round(3).to_string())
    several=[]
    for name,h in k.groupby("model"):
        for r in h.itertuples():
            other=preds[(preds.model==name)&(preds.target==r.target)&preds.case.isna()]
            several.append(dict(case=r.case,model=name,n_other=len(other),
                 value=r.value,other_median=other.value.median(),p0=r.baseline_p,p=r.p))
    save(several,"local_controls")
if __name__=="__main__":
    predict(assemble())
