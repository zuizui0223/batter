"""ACP1 ERA5 sensitivity: build candidate-month atmospheric predictors.
Inputs: downloaded recovery and author reference ZIP artifacts.
No capture-response fitting. Requires numpy/scipy.
"""
import argparse
import collections
import datetime as dt
import hashlib
import io
import json
import math
from pathlib import Path
from zoneinfo import ZoneInfo
import zipfile
import numpy as np
from scipy.io import loadmat
from scipy.special import lambertw

BASE=Path(__file__).resolve().parent
UTC=dt.timezone.utc
FIELDS=["temperature_2m","relative_humidity_2m","surface_pressure","precipitation","wind_speed_10m"]

def alpha(f,t,rh,p):
    T=np.asarray(t)+273.15; pr=1013.25; Tr=293.15
    h=rh*10**(-6.8346*(273.16/T)**1.261+4.6151)*pr/p
    o=p/pr*(24+40400*h*(.02+h)/(.391+h))
    n=p/pr*(T/Tr)**(-.5)*(9+280*h*np.exp(-4.17*((T/Tr)**(-1/3)-1)))
    return 8.686*f*f*(1.84e-11*pr/p*np.sqrt(T/Tr)+(T/Tr)**(-2.5)*(.01275*np.exp(-2239.1/T)/(o+f*f/o)+.1068*np.exp(-3352/T)/(n+f*f/n)))

def distance(a,B=70):
    c=40/np.log(10); b=2*a/c
    r=lambertw(b*np.exp((B+2*a)/c)).real/b
    assert np.max(np.abs(40*np.log10(r)+2*a*(r-1)-B))<1e-8
    return r

def validate_reference(path):
    with zipfile.ZipFile(path) as z:
        names=[n for n in z.namelist() if n.endswith(".mat")]
        assert len(names)==1
        raw=z.read(names[0])
    assert hashlib.md5(raw).hexdigest()=="c3bfe9dea6ea83c3cbaa502f0297dd38"
    d=loadmat(io.BytesIO(raw))
    # Published matrix f axis contains 20000,50000,80000,110000 in Hz.
    f=d["f"].ravel().astype(float); assert np.array_equal(f,[20000,50000,80000,110000])
    t=d["T"].ravel().astype(float); rh=d["RH"].ravel().astype(float); p=d["p"].ravel().astype(float)/100
    a=alpha(f[:,None,None,None],t[None,:,None,None],rh[None,None,:,None],p[None,None,None,:])
    err=np.abs(a-d["AA"]); assert err.size==1178064 and err.max()<1e-10
    return dict(n=int(err.size),max_abs_db_m=float(err.max()),mean_abs_db_m=float(err.mean()),mat_sha256=hashlib.sha256(raw).hexdigest())

def select_window(j,d,r):
    assert d["utc_offset_seconds"]==0
    h=d["hourly"]; times=[dt.datetime.fromisoformat(t).replace(tzinfo=UTC) for t in h["time"]]
    assert all(t2-t1==dt.timedelta(hours=1) for t1,t2 in zip(times,times[1:]))
    assert all(len(h[f])==len(times) for f in FIELDS)
    lookup={t:i for i,t in enumerate(times)}; tz=ZoneInfo(r["tz"]); sun={}
    for s in d["daily"]["sunset"]:
        if s is not None:
            t=dt.datetime.fromisoformat(s).replace(tzinfo=UTC); loc=t.astimezone(tz)
            assert 12<=loc.hour<24 and loc.date() not in sun
            sun[loc.date()]=t
    first,last=map(dt.date.fromisoformat,(j["first"],j["last"]))
    dates=[first+dt.timedelta(days=i) for i in range((last-first).days+1)]
    chosen=[]
    for day in dates:
        if r["window"]=="clock":
            sh,sm=map(int,r["start"].split(":")); eh,em=map(int,r["end"].split(":"))
            st=(dt.datetime.combine(day,dt.time(),tz)+dt.timedelta(hours=sh,minutes=sm)).astimezone(UTC)
            et=(dt.datetime.combine(day,dt.time(),tz)+dt.timedelta(hours=eh+(24 if eh<sh else 0),minutes=em)).astimezone(UTC)
        else:
            assert r["window"] in ("sunset_proxy","sunset6")
            st=sun[day]; et=st+dt.timedelta(hours=6 if r["window"]=="sunset6" else 3)
        t=st.replace(minute=0,second=0,microsecond=0)
        if t<st:t+=dt.timedelta(hours=1)
        while t<et:
            assert t in lookup
            chosen.append(lookup[t]); t+=dt.timedelta(hours=1)
    assert len(set(chosen))==len(chosen)
    a=np.array([h[k] for k in FIELDS],float)[:,chosen].T
    return a,len(dates)

def physical_support(a):
    return np.isfinite(a).all(axis=1)&(a[:,0]>=5)&(a[:,0]<=40)&(a[:,1]>=0)&(a[:,1]<=100)&(a[:,2]>=670)&(a[:,2]<=1070)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("weather",type=Path); p.add_argument("reference",type=Path)
    p.add_argument("--out",type=Path,required=True); args=p.parse_args()
    refaudit=validate_reference(args.reference)
    registry=json.loads((BASE/"ACP1_SURVEY_INTAKE.json").read_text())
    roster=json.loads((BASE/"ACP1_TRAIT_PHYSICS_PREFLIGHT.json").read_text())
    traits={r["species"]:float(r["peak_khz"]) for r in roster["frequency_roster"]}
    assert len(traits)==48 and all(10<=f<=110 for f in traits.values())
    rmap={r["site"]:r for r in registry["records"] if r["periods"]}
    grouped=collections.defaultdict(list); audit=[]
    with zipfile.ZipFile(args.weather) as z:
        manifest=json.loads(z.read("manifest.json"))
        assert len(manifest)==12
        for j in manifest:
            assert j["status"]=="validated_raw" and j["model"]=="era5"
            raw=z.read(j["key"]+".json"); assert hashlib.sha256(raw).hexdigest()==j["sha256"]
            a,nights=select_window(j,json.loads(raw),rmap[j["site"]]); ok=physical_support(a)
            audit.append(dict(site=j["site"],first=j["first"],last=j["last"],window=rmap[j["site"]]["window"],
                candidate_nights=nights,candidate_hours=len(a),physical_hours=int(ok.sum()),outside=int((~ok).sum()),weather_sha256=j["sha256"]))
            grouped[j["site"]].append(a)
    fs=np.array(list(traits.values()))[:,None]*1000
    ref=np.log(distance(alpha(fs,20,70,1013.25)))
    rows=[]; sites=[]
    for site,parts in sorted(grouped.items()):
        a=np.concatenate(parts); ok=physical_support(a)
        assert ok.mean()>=.9
        t,rh,p,rain,wind=a[ok].T
        att=alpha(fs,t,rh,p); r=distance(att); R=np.exp(np.log(r).mean(axis=1)); A=ref[:,0]-np.log(r).mean(axis=1)
        sites.append(dict(site=site,window=rmap[site]["window"],n_hours=len(a),support=int(ok.sum()),support_fraction=float(ok.mean()),
             T=float(t.mean()),RH=float(rh.mean()),p=float(p.mean()),rain=float(rain.mean()),wind=float(wind.mean()),A_min=float(A.min()),A_max=float(A.max()),
             R25_68=float(R[list(traits).index("nyctinomops_laticaudatus")]),R98_1=float(R[list(traits).index("micronycteris_megalotis")])))
        for i,(s,f) in enumerate(traits.items()):
            rr=dict(site=site,species=s,peak_khz=f,n_hours=int(ok.sum()),A70=float(A[i]),R70_m=float(R[i]),alpha_mean=float(att[i].mean()))
            for B in (50,90):
                rr[f"A{B}"]=float(np.log(distance(alpha(f*1000,20,70,1013.25),B))-np.log(distance(att[i],B)).mean())
            rows.append(rr)
    D=np.array([[r["A70"] for r in rows if r["site"]==site] for site in sorted(grouped)])
    ranges=np.ptp(D,axis=0); ix=int(ranges.argmax())
    out=dict(state="ERA5 candidate-month sensitivity; no ecological response",window_policy="UTC hourly timestamps in local clock or sunset half-open interval; historical timezone; equal-hour weights; no exact sampling dates",
        reference_weather=[20,70,1013.25],reference_validation=refaudit,raw_zip_sha256=hashlib.sha256(args.weather.read_bytes()).hexdigest(),
        period_audit=audit,sites=sites,rows=rows,across_site_log_R_ranges=dict(min=float(ranges.min()),median=float(np.median(ranges)),max=float(ranges.max()),max_species=list(traits)[ix]))
    assert len(rows)==480
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("rows","period_audit")},indent=2))
if __name__=="__main__":
    main()
