"""ACP2 physical support audit. No biological response fitted."""
import datetime as dt
import hashlib
import json
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request,urlopen
from zoneinfo import ZoneInfo
import argparse
import numpy as np
import pandas as pd
from build_candidate_windows import alpha,distance

HERE=Path(__file__).resolve().parent
WING=HERE.parents[5]
UTC=dt.timezone.utc
FIELDS=["temperature_2m","relative_humidity_2m","surface_pressure","precipitation","wind_speed_10m"]
SITES={
 "Greensboro":(36.1299,-79.8341,"America/New_York",{
 "eptesicus_fuscus":30.,"lasiurus_cinereus":20.8,"nycticeius_humeralis":40.,"perimyotis_subflavus":43.9}),
 "Nouragues":(4+2/60+30/3600,-(52+40/60+30/3600),"America/Cayenne",{
 "cormura_brevirostris":29.38,"myotis_riparius":57.68,"peropteryx_kappleri":32.,"peropteryx_macrotis":37.35,"saccopteryx_bilineata":45.76,"saccopteryx_leptura":49.54})}
UNITS=["°C","%","hPa","mm","m/s"]

def fetch(site,first,last,out):
    lat,lon,tz,_=SITES[site]
    q=dict(latitude=lat,longitude=lon,start_date=str(first),end_date=str(last),
           models="era5",hourly=",".join(FIELDS),daily="sunrise,sunset",timezone="GMT",
           temperature_unit="celsius",wind_speed_unit="ms",precipitation_unit="mm",elevation="nan")
    url="https://archive-api.open-meteo.com/v1/archive?"+urlencode(q)
    path=out/f"{site}_{first}_{last}.json"
    if not path.exists():
        for attempt in range(2):
            try:
                with urlopen(Request(url,headers={"User-Agent":"batter-ACP2-research"}),timeout=45) as r: raw=r.read()
                json.loads(raw)["hourly"]
                path.write_bytes(raw);break
            except Exception:
                if attempt:raise
                time.sleep(2)
    raw=path.read_bytes();d=json.loads(raw);h=d["hourly"]
    assert d["utc_offset_seconds"]==0
    ts=pd.to_datetime(h["time"],utc=True)
    expected=pd.date_range(str(first),str(last)+"T23:00",freq="h",tz="UTC")
    assert ts.equals(expected)
    assert [d["hourly_units"][f] for f in FIELDS]==UNITS
    frame=pd.DataFrame({f:h[f] for f in FIELDS},index=ts).astype(float)
    zone=ZoneInfo(tz);sun={}
    for kind in ["sunrise","sunset"]:
        vals=pd.to_datetime(d["daily"][kind],utc=True)
        mapped={}
        for t in vals:
            if pd.isna(t):continue
            day=t.tz_convert(zone).date()
            if day in mapped:raise RuntimeError("duplicate local solar date")
            mapped[day]=t
        sun[kind]=mapped
    receipt=dict(site=site,first=str(first),last=str(last),url=url,sha256=hashlib.sha256(raw).hexdigest(),n_hours=len(frame),complete_hours=int(frame.notna().all(axis=1).sum()),grid=[d.get("latitude"),d.get("longitude")])
    return frame,sun,receipt

def support(fr):
    x=fr.to_numpy()
    return np.isfinite(x).all(axis=1)&(x[:,0]>=5)&(x[:,0]<=40)&(x[:,1]>=0)&(x[:,1]<=100)&(x[:,2]>=670)&(x[:,2]<=1070)

def centered(x):
    return x-x.mean(0,keepdims=True)-x.mean(1,keepdims=True)+x.mean()

def projection(y,design):
    x=np.column_stack([z.ravel() for z in design])
    target=y.ravel()
    norm=np.linalg.norm(target)
    keep=np.linalg.norm(x,axis=0)>1e-10
    x=x[:,keep]
    x=x/np.linalg.norm(x,axis=0)
    b=np.linalg.lstsq(x,target,rcond=1e-10)[0]
    return dict(rank=int(np.linalg.matrix_rank(x,tol=1e-10)),cols=int(x.shape[1]),residual_sd=float(np.linalg.norm(target-x@b)/np.sqrt(len(target))),residual_variance_fraction=float(np.linalg.norm(target-x@b)**2/norm**2) if norm>0 else None)

def metrics(site,windows):
    species=list(SITES[site][3]);freq=np.array(list(SITES[site][3].values()))[:,None]
    ref=np.log(distance(alpha(freq*1000,20,70,1013.25)))[:,0]
    A=[];D=[];R=[];W=[];night=[];records=[]
    for name,day,fr in windows:
        ok=support(fr)
        records.append(dict(window=name,night=str(day),expected_hours=len(fr),physical_hours=int(ok.sum()),support=float(ok.mean()) if len(ok) else 0))
        if not len(ok) or ok.mean()<.9:continue
        t,rh,p,rain,wind=fr.to_numpy()[ok].T
        att=alpha(freq*1000,t,rh,p)
        r=distance(att)
        assert np.max(np.abs(40*np.log10(r)+2*att*(r-1)-70))<1e-8
        # Pure physics: averaging log range, not count-weighted.
        lr=np.log(r).mean(axis=1);R.append(lr);A.append(ref-lr)
        D.append(np.log(distance(att,50)).mean(axis=1))
        W.append([t.mean(),rh.mean(),p.mean(),rain.mean(),wind.mean(),(t*t).mean(),(rh*rh).mean(),(t*rh).mean()])
        night.append(str(day))
    if len(A)<4:return {"site":site,"state":"support_stop","records":records}
    A=np.stack(A,axis=1);R=np.stack(R,axis=1);W=np.array(W).T
    inter=centered(A);lf=np.log(freq[:,0])
    d0=[centered(np.outer(lf,w)) for w in W[:5]]
    d1=[centered(np.outer(lf,w)) for w in W]
    d2=[centered(np.outer(np.eye(len(species))[i],w)) for i in range(len(species)) for w in W]
    stat=[]
    for i,s in enumerate(species):
        logspan=np.percentile(R[i],95)-np.percentile(R[i],5)
        stat.append(dict(species=s,peak_khz=float(freq[i,0]),p95_p5_range_ratio=float(np.exp(logspan)),full_range_ratio=float(np.exp(np.ptp(R[i]))),median_range_m=float(np.exp(np.median(R[i])))))
    # The same hour can appear in two towers: deduplicated before windows built.
    per_night=np.stack([A[:,np.array(night)==n].mean(axis=1) for n in sorted(set(night))],axis=1)
    return dict(site=site,state="physical_support_only",n_windows=len(windows),n_admitted_windows=len(night),n_admitted_nights=len(set(night)),n_species=len(species),weather_ranges={f:[float(np.min(w)),float(np.max(w))] for f,w in zip(FIELDS,W[:5])},
        interaction_sd=float(np.std(inter)),interaction_full_range=float(np.ptp(inter)),night_interaction_sd=float(np.std(centered(per_night))),species=stat,
        logPF_linear=projection(inter,d0),logPF_quadratic=projection(inter,d1),species_specific_weather=projection(inter,d2),records=records)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--out",type=Path,required=True);a=ap.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=True)
    source=WING/"foraging_transfer/lagged_activity/recording_checked/paired_windows.csv.gz"
    raw=source.read_bytes()
    sha=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    assert sha=="3e46cc068927af121028775334eda98d9fb58029",(source,sha)
    frame=pd.read_csv(source)
    receipts=[];results=[]
    for site in SITES:
        f=frame[frame.landscape==site]
        days=sorted(set(pd.to_datetime(f.date).dt.date));assert len(days)==(512 if site=="Greensboro" else 9),(site,len(days))
        tz=ZoneInfo(SITES[site][2])
        weather=[];solar={"sunrise":{},"sunset":{}}
        for yr in sorted(set(x.year for x in days)):
            ds=[d for d in days if d.year==yr]
            first=min(ds)-dt.timedelta(days=2);last=max(ds)+dt.timedelta(days=2)
            w,s,r=fetch(site,first,last,out);weather.append(w);receipts.append(r)
            for k in solar:
                for day,val in s[k].items():
                    if day in solar[k]:assert solar[k][day]==val
                    solar[k][day]=val
        w=pd.concat(weather).sort_index();w=w[~w.index.duplicated(keep="first")]
        windows=[]
        if site=="Greensboro":
            # Source date assumed to label the night beginning on that local date.
            # Alternative previous-date mapping is retained as sensitivity.
            for shift,label in [(0,"start_date"),(-1,"end_date_sensitivity")]:
                windows=[]
                for day in days:
                    d=day+dt.timedelta(days=shift)
                    start=solar["sunset"][d];stop=solar["sunrise"][d+dt.timedelta(days=1)]
                    assert start<stop and 4<((stop-start).total_seconds()/3600)<18
                    hours=pd.date_range(start.ceil("h"),stop,freq="h",inclusive="left")
                    windows.append((str(day),day,w.reindex(hours)))
                res=metrics(site,windows);res["date_convention"]=label;results.append(res)
        else:
            keys=f[["station","date","hour"]].drop_duplicates();assert len(keys)==124,len(keys)
            keys=keys[["date","hour"]].drop_duplicates()
            for r in keys.itertuples(index=False):
                day=dt.date.fromisoformat(str(r.date));hour=int(r.hour)
                time0=pd.Timestamp(dt.datetime.combine(day,dt.time(hour),tz)+dt.timedelta(days=int(hour<12))).tz_convert("UTC")
                windows.append((str(time0),day,w.reindex([time0])))
            res=metrics(site,windows);res["date_convention"]="audited_hour_night_date";res["tower_hours"]=124;results.append(res)
    report=dict(state="PHYSICAL_ONLY_NO_RESPONSE_FIT",source_blob=sha,receipts=receipts,results=results,
         caveats=["Shared 2m reanalysis not layer-specific microclimate","Greensboro detector height confounded with horizontal placement","Nouragues only nine independent nights; hours not independent","No dated capture-effort or tracking validation admitted"])
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    for r in results: print(json.dumps({k:v for k,v in r.items() if k!="records"}),flush=True)

if __name__=="__main__":main()
