"""Held-animal, future-night validation of time-resolved flight-height use with and without real foliage profiles."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from scipy.spatial import cKDTree
from scipy.special import logsumexp
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
GPS=HERE.parent/"gps_reference_planes"
sys.path.insert(0,str(GPS))
import wall_to_wall as wall

PANELS=["hypsignathus","phyllostomus_2023"]
ZCOLS=[f"pavd_z_{i}" for i in range(1,13)]
MODELS=["baseline","time","foliage","time_foliage"]


def timing(time,lon,lat):
    """Approximate NOAA sunset (solar centre -0.833 deg); continuous UTC understood."""
    utc=time.dt.hour+time.dt.minute/60+time.dt.second/3600
    gamma=2*np.pi*(time.dt.dayofyear-1+(utc-12)/24)/365
    eq=229.18*(.000075+.001868*np.cos(gamma)-.032077*np.sin(gamma)
               -.014615*np.cos(2*gamma)-.040849*np.sin(2*gamma))
    dec=(.006918-.399912*np.cos(gamma)+.070257*np.sin(gamma)-.006758*np.cos(2*gamma)
         +.000907*np.sin(2*gamma)-.002697*np.cos(3*gamma)+.00148*np.sin(3*gamma))
    phi=np.radians(lat)
    ha=np.degrees(np.arccos((np.cos(np.radians(90.833))-np.sin(phi)*np.sin(dec))/(np.cos(phi)*np.cos(dec))))/15
    solar=(utc+lon/15+eq/60)%24
    after=(solar-(12+ha))%24
    local=time+pd.to_timedelta(lon/15+eq/60,unit="h")
    night=(local-pd.to_timedelta(12,unit="h")).dt.strftime("%Y-%m-%d")
    return after,after<24-2*ha,night


def geoid(xy,path):
    with rasterio.open(path) as ds:
        lon=xy[:,0]%360 if ds.bounds.left>=0 else xy[:,0]
        x,y=(~ds.transform)*(lon,xy[:,1])
        x,y=x-.5,y-.5
        i,j=np.floor(y).astype(int),np.floor(x).astype(int)
        i0,j0=i.min(),j.min()
        a=ds.read(1,window=Window(j0,i0,j.max()-j0+2,i.max()-i0+2))
        fy,fx=y-i,x-j
        i,j=i-i0,j-j0
        return (1-fx)*(1-fy)*a[i,j]+(1-fx)*fy*a[i+1,j]+fx*(1-fy)*a[i,j+1]+fx*fy*a[i+1,j+1]


def points(panel,cache):
    src=next(s for s in json.loads((GPS/"sources.json").read_text())["sources"] if s["id"]==panel)
    path=cache/(panel+".csv")
    raw=path.read_bytes()
    if "hash" in src:
        for kind,digest in src["hash"].items():
            assert hashlib.new(kind,raw).hexdigest()==digest
    assert len(raw)==src["expected_bytes"] and src["datum"]=="ellipsoid"
    df=pd.read_csv(path).rename(columns={"location-long":"lon","location-lat":"lat",src["iid"]:"id",
                                          src["height"]:"height","ground-speed":"speed"})
    assert set(df["individual-taxon-canonical-name"].dropna())=={src["taxon"]}
    valid=df.visible.astype(str).str.lower().isin(["true","1"])
    for k in ["import-marked-outlier","algorithm-marked-outlier","manually-marked-outlier"]:
        if k in df:valid &= ~df[k].astype(str).str.lower().isin(["true","1"])
    df=df[valid & df.speed.between(2,60)].dropna(subset=["lon","lat","height","id","timestamp"]).copy()
    df["timestamp"]=pd.to_datetime(df.timestamp,utc=True)
    df=df.sort_values("timestamp")
    df=df[~df.duplicated(["id","timestamp"],keep=False)].copy()
    df["interval"]=df.timestamp.dt.floor("5min")
    df=df.drop_duplicates(["id","interval"]).reset_index(drop=True)
    t,night,day=timing(df.timestamp,df.lon,df.lat)
    df["night"]=day
    df["hour_after_sunset"]=t
    df["phase"]=np.minimum(2,(t//4).astype(int))
    tiles=np.floor(df[["lon","lat"]]).astype(int)
    ground=np.full(len(df),np.nan)
    for (x,y),chunk in tiles.groupby(["lon","lat"]):
        f=cache/wall.faburl(y,x).split("/")[-1]
        with rasterio.open(f) as raster:
            vals=list(raster.sample(df.loc[chunk.index,["lon","lat"]].to_numpy(),masked=True))
            ground[chunk.index]=[np.nan if v.mask.any() else float(v[0]) for v in vals]
    n=geoid(df[["lon","lat"]].to_numpy(),cache/"us_nga_egm08_25.tif")
    df["agl"]=df.height-n-ground
    counts=dict(panel=panel,sha256=hashlib.sha256(raw).hexdigest(),five_min_fixes=len(df),daytime=int((~night).sum()),
                night_ground_missing=int((night&~np.isfinite(df.agl)).sum()),night_below_ground=int((night&(df.agl<0)).sum()),
                night_60m_or_higher=int((night&(df.agl>=60)).sum()),night_in_domain=int((night&df.agl.between(0,60,inclusive="left")).sum()))
    return df[night & np.isfinite(df.agl)].copy(),counts


def forest_profiles(shots):
    supported=shots[ZCOLS].ge(0).all(axis=1)&np.isfinite(shots[ZCOLS]).all(axis=1)
    return shots[supported & shots.sensitivity.between(.9,1) & shots.rh_99.between(5,150)
                 & shots.dz.eq(5)&shots.degrade_flag.eq(0)&shots.l2a_quality_flag_rel3.eq(1)&shots.l2b_quality_flag_rel3.eq(1)].copy()


def attach(df,panel,cache,radius,days,all_cells=False,past_only=False):
    stem=panel+("_all" if all_cells else "")
    info=json.loads((cache/(stem+"_cell.json")).read_text())
    f=cache/(stem+"_gedi.parquet")
    assert hashlib.sha256(f.read_bytes()).hexdigest()==info["sha256"]
    shots=pd.read_parquet(f)
    good=forest_profiles(shots)
    if not all_cells:
        df=df[(np.floor(df.lat*20)==info["row"])&(np.floor(df.lon*20)==info["col"])].copy()
    source=dict(raw=len(shots),quality=len(good),gedi_parquet_sha256=info["sha256"])
    if df.empty or good.empty:return df.iloc[:0],dict(**source,matches=0,used_shots=0)
    scale=np.array([111195*np.cos(np.radians(df.lat.median())),111195])
    plant=good[ZCOLS].to_numpy().reshape(-1,6,2).mean(2)
    chosen=np.full(len(df),-1)
    dates=(df.timestamp.dt.normalize()-pd.Timestamp("1970-01-01",tz="UTC")).dt.days.to_numpy()
    for day in np.unique(dates):
        lag=good.time.to_numpy()-day
        eligible=abs(lag)<=days
        if past_only:
            eligible &= lag < 0  # Satellite dates have day precision; exclude the same day.
        use=np.flatnonzero(eligible)
        if not len(use):continue
        tree=cKDTree(good.iloc[use][["longitude","latitude"]].to_numpy()*scale)
        ix=np.flatnonzero(dates==day)
        dist,idx=tree.query(df.iloc[ix][["lon","lat"]].to_numpy()*scale)
        chosen[ix[dist<=radius]]=use[idx[dist<=radius]]
    keep=chosen>=0
    out=df.iloc[np.flatnonzero(keep)].copy()
    for j in range(6):out[f"v{j}"]=plant[chosen[keep],j]
    return out,dict(**source,matches=len(out),used_shots=len(set(chosen[keep])),
                    separations_days_median=float(np.median(abs(good.time.to_numpy()[chosen[keep]]-dates[keep]))) if keep.any() else None)


def fit_predict(train,test,model,return_prob=False):
    # Regularized categorical model over six 10-m bands. Availability is conditional on
    # the same horizontal location and the 0–60 m domain at all hours.
    def features(f):
        intercept=np.broadcast_to(np.eye(6),(len(f),6,6))
        parts=[intercept]
        if "time" in model:
            parts.extend([intercept*(f.phase.to_numpy()==j)[:,None,None] for j in (1,2)])
        if "foliage" in model:
            # Unit coefficient is per 0.1 m2/m3 of plant area volume density.
            v=f[[f"v{i}" for i in range(6)]].to_numpy()/.1
            parts.append((v-v.mean(1,keepdims=True))[:,:,None])
        return np.concatenate(parts,axis=2)
    X=features(train)
    y=train.bin.to_numpy()
    # Equal animals, nights within animal, and observed events within night.
    w=1/(train.groupby("id").night.transform("nunique")*train.groupby(["id","night"]).id.transform("size")).to_numpy()
    w/=w.sum()
    def objective(b):
        eta=X@b
        logp=eta-logsumexp(eta,axis=1,keepdims=True)
        p=np.exp(logp)
        prob_loss=-w@logp[np.arange(len(y)),y]
        p[np.arange(len(y)),y]-=1
        return prob_loss+.01*(b@b)/2,np.einsum("i,ij,ijk->k",w,p,X)+.01*b
    res=minimize(objective,np.zeros(X.shape[2]),method="L-BFGS-B",jac=True)
    assert res.success
    eta=features(test)@res.x
    if return_prob:
        return np.exp(eta-logsumexp(eta,axis=1,keepdims=True))
    return logsumexp(eta,axis=1)-eta[np.arange(len(test)),test.bin.to_numpy()]


def score(df,models):
    rows=[]
    for (animal,night),te in df.groupby(["id","night"]):
        tr=df[df.id.ne(animal)&df.night.lt(night)]
        if tr.id.nunique()<2 or tr.night.nunique()<2:continue
        row=dict(id=animal,night=night,n=len(te))
        row.update({m:float(fit_predict(tr,te,m).mean()) for m in models})
        rows.append(row)
    if not rows:return dict(scored_fixes=0,animals=0,animal_nights=0)
    r=pd.DataFrame(rows)
    by=r.groupby("id")[models].mean()
    out=dict(scored_fixes=int(r.n.sum()),animals=r.id.nunique(),animal_nights=len(r),**by.mean().to_dict())
    if len(by)>=3:
        rng=np.random.default_rng(1041203)
        ix=rng.integers(len(by),size=(1999,len(by)))
        for a,b in [("baseline","time"),("foliage","time_foliage")]:
            if b in by:
                gain=(by[a]-by[b]).to_numpy()[ix].mean(1)
                out[a+"_minus_"+b+"_lo"],out[a+"_minus_"+b+"_hi"]=np.quantile(gain,[.025,.975])
    return out


def main(cache):
    scores=[]
    cover=[]
    phases=[]
    geographic={}
    for panel in PANELS:
        f,base=points(panel,cache)
        has=(cache/(panel+"_gedi.parquet")).is_file() and (cache/(panel+"_cell.json")).is_file()
        settings=[("time_all",0,0)]+([("primary",100,365),("near",30,365),("wider",250,365),("season",100,90)] if has else [])
        if (cache/(panel+"_all_cell.json")).is_file():
            settings.extend([("all_cells_100m",100,365),("all_cells_90days",100,90),
                             ("all_cells_prior_year",100,365)])
        for name,radius,days in settings:
            sub,meta=attach(f,panel,cache,radius,days,name.startswith("all_cells"),
                            past_only=name=="all_cells_prior_year") if radius else (f,{})
            cover.append({**base,"setting":name,**meta})
            for offset in ([-10,0,10] if name in ("primary","all_cells_100m") else [0]):
                z=sub.agl+offset
                group=sub[z.between(0,60,inclusive="left")].copy()
                group["bin"]=(z.loc[group.index]//10).astype(int)
                if offset==0 and name in ("time_all","primary","all_cells_100m","all_cells_prior_year"):
                    geographic[(panel,name)]=group
                    for phase in range(3):
                        section=group[group.phase.eq(phase)]
                        phases.append(dict(panel=panel,setting=name,phase_start_hours=phase*4,
                                           fixes=len(section),animals=section.id.nunique(),
                                           nights=section.night.nunique(),
                                           median_height_of_recorded_fixes_m=section.agl.median()))
                scores.append(dict(panel=panel,setting=name,offset_m=offset,usable=len(group),
                                   **score(group,MODELS if radius else MODELS[:2])))
    pd.DataFrame(scores).to_csv(HERE/"night_scores.csv",index=False,float_format="%.8g")
    pd.DataFrame(cover).to_csv(HERE/"tracking_coverage.csv",index=False,float_format="%.8g")
    pd.DataFrame(phases).to_csv(HERE/"phase_coverage.csv",index=False,float_format="%.8g")
    transfer=[]
    for name in ["time_all","primary","all_cells_100m","all_cells_prior_year"]:
        # Only the earlier campaign may train a genuinely future and geographically new test.
        tr=geographic.get((PANELS[0],name))
        te=geographic.get((PANELS[1],name))
        if tr is None or te is None:continue
        row=dict(setting=name,training_fixes=len(tr),test_fixes=len(te),train_animals=tr.id.nunique(),test_animals=te.id.nunique())
        if tr.id.nunique()>=2 and tr.night.nunique()>=2 and len(te):
            assert tr.night.max()<te.night.min()
            for m in (MODELS[:2] if name=="time_all" else MODELS):
                loss=te.assign(loss=fit_predict(tr,te,m)).groupby(["id","night"]).loss.mean()
                row[m]=loss.groupby(level=0).mean().mean()
        transfer.append(row)
    pd.DataFrame(transfer).to_csv(HERE/"cross_campaign_scores.csv",index=False,float_format="%.8g")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    with threadpool_limits(limits=1):
        main(ap.parse_args().cache)
