"""G32b recorded exposure, candidate acoustic bursts, and independent array measurement diagnostic."""
from pathlib import Path
import sys,io,json,hashlib,zipfile,datetime as dt,re
import numpy as np,pandas as pd,openpyxl,requests
from PIL import Image
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=="1d5cf7ded77fa792cf23aa87fc7ab207635b45112fa9109aeef507b50a72d3e5"
pins={"Acoustic-GPS_logger(GPS_coordinate).CSV":"ba2ff65768b458a541737cb359325c81de5f094a9be898489102f64ff4dc2cb5","Acoustic-GPS_logger(Pulse_emission_timing).xlsx":"70bb6b22c70f8e410f36c718102144c1f0d0fd661b75ecce58951eae1159a87f","Microphone-array_data.xlsx":"0343ca7db720e32f5269877da5eefa44007bf99b4b1a81ebb12f24bcf8be1c0a","README.md":"d8ff1f7bebb3c3835e3e6c59262ac2372ab560ef3fb733f9838e819c67ec1093"}
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None
    files={}
    for name,h in pins.items():
        ns=[n for n in z.namelist() if Path(n).name==name and "niga/" in n]
        assert len(ns)==1,(name,ns)
        b=z.read(ns[0]);assert sha(b)==h;files[name]=b
def sec(x):
    if isinstance(x,dt.datetime):x=x.time()
    if isinstance(x,dt.time):return x.hour*3600+x.minute*60+x.second+x.microsecond/1e6
    if isinstance(x,dt.timedelta):return x.total_seconds()
    if isinstance(x,(int,float)) and 0<=x<1:return float(x)*86400
    s=str(x).strip()
    m=re.search(r"(\d{1,2}):(\d{2}):(\d{2}(?:\.\d+)?)",s)
    if not m:raise ValueError("unparsed time")
    a,b,c=map(float,m.groups());return 3600*a+60*b+c
d=pd.read_csv(io.BytesIO(files["Acoustic-GPS_logger(GPS_coordinate).CSV"]),sep=None,engine="python")
assert len(d)==371 and d["JST date"].nunique()==1
gps=np.array([sec(x) for x in d["JST time"]])
assert np.all(np.diff(gps)>0)
asl=d["altitude asl [m]"].to_numpy(float);assert np.isfinite(asl).all()
def degrees(v):
    a=np.floor(v/100);b=v-100*a;assert np.all((b>=0)&(b<60))
    return a+b/60
lat=degrees(d.latitude.to_numpy(float))*np.where(d["north and south"]=="N",1,-1)
lon=degrees(d.longitude.to_numpy(float))*np.where(d["east and west"]=="E",1,-1)
assert ((lat>=40)&(lat<=46)&(lon>=140)&(lon<=146)).all(),"GPGGA coordinate support failed"
fix=d["GPS fix quality"].isin([1,2]).to_numpy()
w=openpyxl.load_workbook(io.BytesIO(files["Acoustic-GPS_logger(Pulse_emission_timing).xlsx"]),read_only=True,data_only=True)
assert len(w.sheetnames)==1
vals=[r[0] for r in w.active.values if r[0] is not None]
pulse=np.array([sec(x) for x in vals])
# Floating errors from conversion of clock fields removed at microsecond resolution, no rounding to match count.
pus=np.rint(pulse*1e6).astype(np.int64)
assert (np.diff(pus)>=0).all() and len(pus)==28935
pulse=pus/1e6
audit={"gps_fixes":len(d),"gps_date_n":int(d["JST date"].nunique()),"gps_duration_s":float(gps[-1]-gps[0]),"gps_gap_counts":{str(k):int(v) for k,v in zip(*np.unique(np.round(np.diff(gps),6),return_counts=True))},"valid_fix_quality":int(fix.sum()),"asl_range":[float(asl.min()),float(asl.max())],"pulses":len(pulse),"pulse_duplicates":int((np.diff(pus)==0).sum()),"pulse_span_s":float(pulse[-1]-pulse[0]),"acoustic_envelope_overlap_s":max(0.,float(min(gps[-1],pulse[-1])-max(gps[0],pulse[0])))}
print("G32B_SCHEMA="+json.dumps(audit,separators=(",",":")),flush=True)
def bursts(minp=5,cap=100000,inclusive=False):
    ipi=np.diff(pus)
    keep=ipi<=20000 if inclusive else ipi<20000
    starts=np.r_[0,np.flatnonzero(~keep)+1];ends=np.r_[np.flatnonzero(~keep),len(pus)-1]
    eligible=(ends-starts+1>=minp)
    if cap is not None:eligible &= pus[ends]-pus[starts]<=cap
    st=starts[eligible];en=ends[eligible]
    return pulse[en],{"bursts":len(en),"pulses_in_bursts":int((en-st+1).sum()),"duration_ms_range":[float((pus[en]-pus[st]).min()/1e3),float((pus[en]-pus[st]).max()/1e3)] if len(en) else None}
rules={"literal5":bursts(),"six":bursts(minp=6),"long_runs":bursts(cap=None),"inclusive20":bursts(inclusive=True)}
audit["rules"]={k:v[1] for k,v in rules.items()}
# GSI PNG signed centimetres. No tile coordinates emitted in public summary.
cache={};tile_receipts=[]
def tile(kind,z,x,y):
    key=(kind,z,x,y)
    if key in cache:return cache[key]
    u=f"https://cyberjapandata.gsi.go.jp/xyz/{kind}/{z}/{x}/{y}.png"
    try:
        r=requests.get(u,timeout=(5,12))
        t={"kind":kind,"status":r.status_code}
        if r.status_code==200 and r.content[:8]==b"\x89PNG\r\n\x1a\n":
            a=np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB"),dtype=np.int64)
            assert a.shape==(256,256,3)
            v=a[:,:,0]*65536+a[:,:,1]*256+a[:,:,2];m=v==8388608
            x0=np.where(v>8388608,v-16777216,v).astype(float)/100
            x0[m]=np.nan;cache[key]=x0;t["hash"]=sha(r.content)
        else:cache[key]=None
        tile_receipts.append(t)
    except Exception as e:
        cache[key]=None;tile_receipts.append({"kind":kind,"error":type(e).__name__})
    return cache[key]
def ground(kind,z):
    scale=2**z*256
    X=np.floor((lon+180)/360*scale).astype(int)
    Y=np.floor((1-np.arcsinh(np.tan(np.radians(lat)))/np.pi)/2*scale).astype(int)
    zz=np.full(len(lat),np.nan)
    for i in range(len(lat)):
        a=tile(kind,z,int(X[i]//256),int(Y[i]//256))
        if a is not None:zz[i]=a[Y[i]%256,X[i]%256]
    return zz
dem10=ground("dem_png",14)
dem5=np.full(len(d),np.nan);kind5=np.full(len(d),"",object)
for kind in ["dem5a_png","dem5b_png","dem5c_png"]:
    z=ground(kind,15);take=~np.isfinite(dem5)&np.isfinite(z);dem5[take]=z[take];kind5[take]=kind
    if np.isfinite(dem5).all():break
audit["terrain"]={"DEM10B_n":int(np.isfinite(dem10).sum()),"DEM5_n":int(np.isfinite(dem5).sum()),"DEM5_sources":{str(k):int(v) for k,v in zip(*np.unique(kind5,return_counts=True))},"tiles":len(tile_receipts),"tile_status_counts":{str(k):int(v) for k,v in pd.Series([x.get("status",x.get("error")) for x in tile_receipts]).value_counts().items()},"tile_hashes":sorted([x["hash"] for x in tile_receipts if "hash" in x]),"date":"2026-12-13","negative_AGL_DEM10B":int((asl-dem10<0).sum()),"negative_AGL_DEM5":int((asl-dem5<0).sum())}
ok=np.isfinite(dem10)&np.isfinite(dem5)
audit["terrain"]["DEM5_minus_DEM10B_abs_mean"]=float(abs(dem5[ok]-dem10[ok]).mean()) if ok.any() else None
checks=0;maxerr=0.
def eq(a,b,tol=1e-8):
    global checks,maxerr
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(a.shape,b.shape)
    e=float(np.max(abs(a-b),initial=0));checks+=a.size;maxerr=max(maxerr,e);assert e<tol,(e,tol)
# Exact piecewise linear time measure over fixed altitude bands and clock blocks.
def integrate(z,event,gap=5.5,block=300,silent=False,edges=(0,30,100),support=None):
    n=len(edges)+1;bb={};seg=[];matched=[];missed=0
    if support is None:support=np.ones(len(gps),bool)
    def bucket(t):
        k=int(np.floor(t/block)) if block else 0
        return bb.setdefault(k,{"time":np.zeros(n),"exposure_z":0.,"counts":np.zeros(n),"event_z":0.})
    for i in range(len(gps)-1):
        a,b=gps[i:i+2]
        if not (fix[i] and fix[i+1] and support[i] and support[i+1] and np.isfinite(z[i:i+2]).all() and 0<b-a<=gap):continue
        l=max(a,pulse[0]);r=min(b,pulse[-1])
        if r<=l:continue
        if silent:
            pp=pulse[(pulse>=l)&(pulse<=r)]
            if np.max(np.diff(np.r_[l,pp,r]),initial=0)>5:continue
        slope=(z[i+1]-z[i])/(b-a)
        points=[l,r]
        if block:
            points+=list(np.arange((np.floor(l/block)+1)*block,r,block))
        if abs(slope)>1e-12:
            points += [a+(h-z[i])/slope for h in edges if l<a+(h-z[i])/slope<r]
        points=np.unique(points)
        for u,v in zip(points[:-1],points[1:]):
            mid=(u+v)/2;h=z[i]+slope*(mid-a);k=int(np.searchsorted(edges,h,side="right"));q=bucket(mid)
            q["time"][k]+=v-u;q["exposure_z"]+=(v-u)*h
        seg.append((l,r,i))
    if not seg:return {"status":"no exposure"}
    starts=np.array([q[0] for q in seg])
    for t in event:
        i=int(np.searchsorted(starts,t,side="right")-1)
        if i<0 or not (seg[i][0]<=t<seg[i][1]):
            missed+=1;continue
        k=seg[i][2];h=z[k]+(z[k+1]-z[k])*(t-gps[k])/(gps[k+1]-gps[k])
        q=bucket(t);q["counts"][np.searchsorted(edges,h,side="right")]+=1;q["event_z"]+=h;matched.append(float(h))
    nt=sum(q["time"].sum() for q in bb.values());cnt=len(matched);ts=sum((q["time"] for q in bb.values()),np.zeros(n));ns=sum((q["counts"] for q in bb.values()),np.zeros(n))
    eq(ts.sum(),sum(r-l for l,r,_ in seg));eq(ns.sum(),cnt);eq(cnt+missed,len(event))
    obsmean=float(np.mean(matched)) if cnt else None
    ez=sum(q["exposure_z"] for q in bb.values())/nt
    expected=np.zeros(n);expz=0.
    for q in bb.values():
        t=q["time"].sum();c=q["counts"].sum()
        if c:
            assert t>0
            expected+=q["time"]*c/t;expz+=q["exposure_z"]*c/t
    eq(expected.sum(),cnt)
    return {"status":"ok","segments":len(seg),"time_s":nt,"events_matched":cnt,"events_unmatched":missed,"blocks":len(bb),"edges":list(edges),
        "bands":[{"time_s":float(t),"events":int(c),"time_share":float(t/nt),"event_share":float(c/cnt) if cnt else None,"rate_min":float(60*c/t) if t else None,"expected_pooled":float(cnt*t/nt),"expected_block":float(e),"excess_block":float(c-e)} for t,c,e in zip(ts,ns,expected)],
        "exposure_mean":float(ez),"event_mean":obsmean,"shift_pooled":float(obsmean-ez) if cnt else None,"expected_event_mean_block":float(expz/cnt) if cnt else None,"shift_block":float(obsmean-expz/cnt) if cnt else None}
arms={}
def arm(name,z,rule="literal5",gap=5.5,block=300,silent=False,edges=(0,30,100),support=None):
    arms[name]=integrate(z,rules[rule][0],gap,block,silent,edges,support)
# ASL always reported, not a substitute for ground-relative height.
arm("ASL",asl,edges=(150,200,250,300,350))
if np.isfinite(dem10).all():
    z=asl-dem10
    for name,rule,gap,block,silent,off in [("main","literal5",5.5,300,False,0),("six","six",5.5,300,False,0),("long_runs","long_runs",5.5,300,False,0),("inclusive20","inclusive20",5.5,300,False,0),("gap10","literal5",10.5,300,False,0),("gap15","literal5",15.5,300,False,0),("block10","literal5",5.5,600,False,0),("pulse_gap5","literal5",5.5,300,True,0),("offset20","literal5",5.5,300,False,20),("offset30","literal5",5.5,300,False,30)]:
        arm(name,z+off,rule,gap,block,silent)
    if np.isfinite(dem5).mean()>=.9:
        supp=np.isfinite(dem5)
        arm("DEM10_common",z,support=supp);arm("DEM5_common",asl-dem5,support=supp)
# Array data: distance columns supply actual attack coordinate row, without outcome-based index choice.
w=openpyxl.load_workbook(io.BytesIO(files["Microphone-array_data.xlsx"]),read_only=True,data_only=True)
seq=[];stops=[]
def numeric(x):
    try:return float(x)
    except (TypeError,ValueError):return np.nan
for s in w:
    rows=list(s.values);h=[str(x or "") for x in rows[0]]
    it=[i for i,x in enumerate(h) if "Time" in x and "[s]" in x]
    iz=[i for i,x in enumerate(h) if "Flight Height" in x]
    ia=[i for i,x in enumerate(h) if "Distance to the" in x and "Attack point" in x]
    if len(it)!=1 or len(iz)!=1 or not ia:stops.append({"sheet":s.title,"stop":"schema"});continue
    t=np.array([numeric(r[it[0]]) for r in rows[1:]]);z=np.array([numeric(r[iz[0]]) for r in rows[1:]])
    attack=[]
    for k in ia:
        v=np.array([numeric(r[k]) for r in rows[1:]])
        idx=np.flatnonzero(v==0)
        if len(idx)!=1 or not np.isfinite(z[idx[0]]) or not np.isfinite(t[idx[0]]):
            stops.append({"sheet":s.title,"column":k,"zero_count":len(idx)});continue
        attack.append(int(idx[0]))
    seq.append({"sheet":s.title,"date":s.title[:8],"t":t,"z":z,"attacks":attack,"attack_columns":len(ia)})
array={"sheets":len(w.sheetnames),"attack_columns":sum(x["attack_columns"] for x in seq),"valid_attack_rows":sum(len(x["attacks"]) for x in seq),"stops":stops,"arms":{}}
for gap in [.5,.25,1.]:
    data=[]
    for s in seq:
        t,z=s["t"],s["z"]
        dif=np.diff(t);ok=np.isfinite(t[:-1])&np.isfinite(t[1:])&np.isfinite(z[:-1])&np.isfinite(z[1:])&(dif>0)&(dif<=gap)
        if not ok.any():continue
        covered=np.r_[ok,False]|np.r_[False,ok]
        idx=[i for i in s["attacks"] if covered[i]]
        if not idx:continue
        time=dif[ok].sum();mu=((z[:-1][ok]+z[1:][ok])/2*dif[ok]).sum()/time
        zz=z[idx];data.append({"date":s["date"],"n":len(idx),"exposure_s":float(time),"attack_mean":float(zz.mean()),"exposure_mean":float(mu),"delta":float(zz.mean()-mu),"abs_delta":float(abs(zz-mu).mean())})
    if not data:array["arms"][str(gap)]={"status":"no support"};continue
    df=pd.DataFrame(data);b=df.groupby("date")[["delta","abs_delta","attack_mean","exposure_mean"]].mean()
    dele=[float(b.drop(k).delta.mean()) for k in b.index if len(b)>1]
    array["arms"][str(gap)]={"sequences":len(df),"dates":len(b),"attacks":int(df.n.sum()),"exposure_s":float(df.exposure_s.sum()),"mean":b.mean().to_dict(),"date_wins":int((b.delta>0).sum()),"positive_sequences":int((df.delta>0).sum()),"date_delete":[min(dele),max(dele)] if dele else None,"sequence_equal":df[["delta","abs_delta"]].mean().to_dict()}
result={"source":audit,"arms":arms,"array":array,"checks":checks,"max_error":maxerr}
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("G32B_RESULT="+json.dumps({**result,"result_sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False),flush=True)
