#!/usr/bin/env python3
"""V6: full ACC byte verification, same-cohort continuous spectral covariates."""
import argparse,csv,io,json,hashlib,re,math,bisect
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np,requests
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter
from v4b_acc_join import gps_source, SIZE, ACC, PREFIX, sha, ts, norm, v1,v2,pre,wall,need
from v5_acc_conditional import state_keys
NU=4.
MD5="0b135d62eb1025d32a767f0dbf063953"
MODELS=["E","A","T0","B","P","PA"]
def fit_t_penalty(x,y,w,n_behavior=0,penalty=.01):
    penalties=np.full(x.shape[1],.01)
    if n_behavior:penalties[-n_behavior:]=penalty
    mu=w@x;scale=np.sqrt(w@((x-mu)**2));scale[scale<1e-10]=1
    X=np.column_stack([np.ones(len(y)),(x-mu)/scale])
    b0=np.zeros(X.shape[1]);b0[0]=float(w@y);start=np.r_[b0,np.log(np.clip(np.median(abs(y-b0[0]))*1.5,10,500))]
    def fg(theta):
        b=theta[:-1];ls=theta[-1];sd=np.exp(ls);z=(y-X@b)/sd;den=NU+z*z
        value=ls+(NU+1)/2*float(w@np.log1p(z*z/NU))+.5*float((b[1:]**2)@penalties)/100**2
        grad=-X.T@(w*(NU+1)*z/(den*sd));grad[1:]+=penalties*b[1:]/100**2
        return value,np.r_[grad,float(w@(1-(NU+1)*z*z/den))]
    opt=minimize(fg,start,jac=True,method="L-BFGS-B",bounds=[(None,None)]*len(b0)+[(np.log(5),np.log(1000))],options={"maxiter":1000,"ftol":1e-12,"gtol":1e-7})
    need(np.isfinite(opt.x).all() and np.isfinite(opt.fun) and opt.success,"vertical optimizer")
    z=opt.x.copy();_,grad=fg(z)
    if z[-1]<=np.log(5)+1e-7:grad[-1]=min(0,grad[-1])
    if z[-1]>=np.log(1000)-1e-7:grad[-1]=max(0,grad[-1])
    need(np.max(abs(grad))<.002,"optimizer gradient")
    return dict(mu=mu,scale=scale,b=z[:-1],sd=float(np.exp(z[-1])),gradient=float(np.max(abs(grad))))

def request_blocks():
    headers={"User-Agent":"batter-full-acc-stream-v6/1.0","Accept-Encoding":"identity"}
    with requests.get(ACC,headers=headers,stream=True,timeout=(30,150)) as r:
        length=r.headers.get("Content-Length")
        full=(r.status_code==200 and (length is None or length==str(SIZE))) or (r.status_code==206 and r.headers.get("Content-Range")==f"bytes 0-{SIZE-1}/{SIZE}")
        if full:
            yield from r.iter_content(1048576)
            return
    # If the initial server response is partial, try contiguous exact ranges.
    for a in range(0,SIZE,48_000_000):
        b=min(SIZE,a+48_000_000)-1
        with requests.get(ACC,headers={**headers,"Range":f"bytes={a}-{b}"},stream=True,timeout=(30,150)) as r:
            r.raise_for_status()
            need(r.status_code==206 and r.headers.get("Content-Range")==f"bytes {a}-{b}/{SIZE}","full range response")
            n=0
            for raw in r.iter_content(1048576):
                n+=len(raw);need(n<=b-a+1,"range overflow");yield raw
            need(n==b-a+1,"range byte count")
def feature(x,hz):
    x=np.asarray(x,float);x-=x.mean(0)
    rms=float(np.sqrt(np.mean(x*x)))
    _,u=np.linalg.eigh(x.T@x);pc=x@u[:,-1]
    p=abs(np.fft.rfft(pc*np.hanning(len(pc))))**2;f=np.fft.rfftfreq(len(pc),1/hz);p[0]=0.
    if p.sum()>1e-12:
        k=int(np.argmax(p));peak=float(f[k]);power=float(p[abs(f-peak)<=.3].sum()/p.sum())
    else:peak=power=0.
    return (bool(2<=peak<=8 and power>=.5),peak,power,float(np.log1p(rms)),float(hz))
def windows(g):
    by=defaultdict(list);es=g["events"]
    for a,b in g["pairs"]:
        ea,eb=es[a],es[b]
        if g["prev"].get(b)!=a:continue
        k=(ea["who"],ea["tag"]);t0,t1=ea["t"],eb["t"]
        by[k].append((t0-(t1-t0),t1))
    merged={}
    for k,rows in by.items():
        out=[]
        for a,b in sorted(rows):
            if out and a<=out[-1][1]:out[-1][1]=max(out[-1][1],b)
            else:out.append([a,b])
        merged[k]=([x[0] for x in out],out)
    return merged
def full_decode(g,receipt):
    old=json.loads((v1.HERE/"V5_ACC_CONDITIONAL_RECEIPT.json").read_text())["acceleration"]
    ranges=sorted(old["original"]["chunks"]+old["additional"]["chunks"],key=lambda x:x["start"])
    need(len(ranges)==19 and sum(x["bytes"] for x in ranges)==228000000,"range registry")
    starts=[x["start"] for x in ranges];rh=[hashlib.sha256() for x in ranges]
    md=hashlib.md5();sh=hashlib.sha256();prefix=hashlib.sha256()
    bywin=windows(g);counts=Counter();axes=Counter();freqs=Counter()
    seen=set();events={};dups=set();bursts={};sample={}
    header=None;ix=None;pos=0;linepos=0;pending=b""
    def process(line,lo,hi,terminated):
        nonlocal header,ix
        if not line.strip():return
        if header is None:
            need(lo==0,"header position")
            header=next(csv.reader([line.decode("utf-8-sig").rstrip("\r")],strict=True))
            ix={norm(x):k for k,x in enumerate(header)}
            req=["event_id","visible","eobs_acceleration_axes","eobs_acceleration_sampling_frequency_per_axis","eobs_accelerations_raw","eobs_start_timestamp","tag_local_identifier","individual_local_identifier"]
            need(len(ix)==len(header) and all(k in ix for k in req),"ACC header")
            return
        counts["raw_nonblank_rows"]+=1
        try:
            vals=next(csv.reader([line.decode("utf-8").rstrip("\r")],strict=True))
        except Exception:counts["csv_invalid"]+=1;return
        if len(vals)!=len(header):counts["csv_invalid"]+=1;return
        get=lambda k:vals[ix[k]].strip()
        ax=get("eobs_acceleration_axes");axes[ax]+=1
        hz=pre.number(get("eobs_acceleration_sampling_frequency_per_axis"))
        if hz is not None:freqs[str(hz)]+=1
        t=ts(get("eobs_start_timestamp"));who=get("individual_local_identifier");tag=get("tag_local_identifier");eid=get("event_id")
        if t is None or not pre.present(who) or not pre.present(tag) or not pre.present(eid):counts["missing_key"]+=1;return
        key=(who,tag,t)
        if key in seen:dups.add(key);counts["repeat_time_key_rows"]+=1
        seen.add(key)
        if eid in events:dups.add(key);dups.add(events[eid]);counts["repeat_event_rows"]+=1
        events[eid]=key
        if get("visible").lower() in pre.FALSE:counts["flagged"]+=1;return
        if re.sub(r"[^A-Z]","",ax.upper())!="XYZ":counts["axis_not_xyz"]+=1;return
        if hz is None or not 10<=hz<=100:counts["frequency_invalid"]+=1;return
        w=bywin.get((who,tag))
        if w is None:counts["outside_candidate_windows"]+=1;return
        k=bisect.bisect_right(w[0],t)-1
        if k<0 or t>=w[1][k][1]:counts["outside_candidate_windows"]+=1;return
        s=get("eobs_accelerations_raw")
        if not re.fullmatch(r"\d+(?:\s+\d+)*",s):counts["invalid_raw_vector"]+=1;return
        x=np.fromstring(s,sep=" ",dtype=np.int32)
        if len(x)%3 or np.any(x<0) or np.any(x>4095) or not 5<=len(x)/3/hz<=30:counts["invalid_vector_length_or_range"]+=1;return
        end=t+round(len(x)/3/hz*1e6)
        if end>w[1][k][1]:counts["not_complete_in_candidate_union"]+=1;return
        val=(t,end,*feature(x.reshape(-1,3),hz));bursts[key]=val;counts["decoded_candidate_burst_rows"]+=1
        q=bisect.bisect_right(starts,lo)-1
        if q>=0:
            z=ranges[q]
            # Old range parser excludes first record at nonzero chunk start, and final
            # partial line; EOF without newline is admitted only for the final chunk.
            if (lo>z["start"] or z["start"]==0) and hi<=z["end"]+1 and (terminated or z["end"]==SIZE-1):
                sample[key]=val
    for block in request_blocks():
        if not block:continue
        stop=pos+len(block);need(stop<=SIZE,"source byte overflow")
        md.update(block);sh.update(block)
        if pos<4000000:prefix.update(block[:min(len(block),4000000-pos)])
        for i,z in enumerate(ranges):
            a=max(pos,z["start"]);b=min(stop,z["end"]+1)
            if a<b:rh[i].update(block[a-pos:b-pos])
        data=pending+block
        lines=data.split(b"\n");pending=lines.pop()
        for line in lines:
            end=linepos+len(line)+1;process(line,linepos,end,True);linepos=end
        pos=stop
        need(len(pending)<1_000_000,"record length")
        receipt["bytes_read"]=pos
        if pos//200_000_000!=(pos-len(block))//200_000_000:print(f"V6_STREAM_BYTES {pos}",flush=True)
    if pending:process(pending,linepos,linepos+len(pending),False);linepos+=len(pending)
    receipt.update(bytes_read=pos,source_md5=md.hexdigest(),source_sha256=sh.hexdigest(),prefix_sha256=prefix.hexdigest(),raw_counts=dict(counts),axis_codes=dict(axes),sampling_rates_hz=dict(freqs),structural_unique_keys=len(seen),duplicate_keys=len(dups))
    need(pos==linepos==SIZE and md.hexdigest()==MD5,"full ACC length or checksum mismatch")
    need(prefix.hexdigest()==PREFIX,"prefix mismatch")
    check=[h.hexdigest()==z["sha256"] for h,z in zip(rh,ranges)]
    receipt["v5_range_hash_checks"]=sum(check);need(all(check),"prior byte range mismatch")
    receipt["decoded_duplicate_keys_removed"]=sum(k in bursts for k in dups)
    for k in dups:bursts.pop(k,None);sample.pop(k,None)
    def group(rows):
        out=defaultdict(list)
        for k,v in rows.items():out[k[:2]].append(v)
        for k in out:out[k].sort(key=lambda a:a[0])
        return out
    receipt.update(status="FULL_SOURCE_VERIFIED",decoded_unique_candidate_bursts=len(bursts),decoded_candidate_individuals=len({k[0] for k in bursts}),decoded_periodic_bursts=sum(v[2] for v in bursts.values()))
    return group(bursts),group(sample)
def summarize_window(rows,times,t0,t1):
    a=np.searchsorted(times,t0);b=np.searchsorted(times,t1,side="left")
    rows=[x for x in rows[a:b] if x[1]<=t1]
    if len(rows)<2:return None
    gap=max([(rows[0][0]-t0)/1e6,(t1-rows[-1][1])/1e6]+[(y[0]-x[0])/1e6 for x,y in zip(rows[:-1],rows[1:])])
    if gap>75:return None
    n=sum(x[2] for x in rows)
    state="all_periodic" if n==len(rows) else "none_periodic" if n==0 else "mixed"
    # spectral features first, then acquisition nuisance.
    x=np.asarray([r[3:7] for r in rows],float).mean(0)
    z=np.r_[x[:3],x[3],len(rows),gap/((t1-t0)/1e6)]
    need(np.isfinite(z).all(),"features")
    return z,state
def interval_features(g,by):
    es=g["events"];times={k:np.array([x[0] for x in r],np.int64) for k,r in by.items()};out={};cnt=Counter()
    for a,b in g["pairs"]:
        ea,eb=es[a],es[b];t0,t1=ea["t"],eb["t"];key=(ea["who"],ea["tag"])
        k=(ea["who"],*ea["xy"],*eb["xy"],t1-t0)
        c=p=None
        if g["prev"].get(b)==a:
            r=by.get(key,[]);t=times.get(key,np.array([],np.int64))
            c=summarize_window(r,t,t0,t1);p=summarize_window(r,t,t0-(t1-t0),t0)
        cnt["concurrent_"+(c[1] if c else "unknown")]+=1;cnt["lagged_"+(p[1] if p else "unknown")]+=1
        if c and p:cnt["both"]+=1
        out.setdefault(k,[]).append((c,p))
    return out,dict(cnt)
def join(d,features):
    C=np.full((len(d["ids"]),6),np.nan);L=C.copy();state=Counter();amb=0
    for i,(xy,who,dt) in enumerate(zip(d["xy"],d["ids"],d["dt"])):
        k=(str(who),*xy.ravel(),round(dt*1e6));z=features.get(k,[])
        if len(z)!=1:amb+=1;continue
        c,p=z[0];state[c[1] if c else "unknown"]+=1
        if c:C[i]=c[0]
        if p:L[i]=p[0]
    def gate(mask):
        n=Counter(d["ids"][mask]);return mask&np.isin(d["ids"],[i for i,m in n.items() if m>=10])
    mc=np.isfinite(C).all(1);ml=np.isfinite(L).all(1);both=mc&ml
    masks={"concurrent":gate(mc),"both":gate(both)}
    sup={"ambiguous_keys":amb,"state_counts":dict(state),"concurrent_raw":int(mc.sum()),"lagged_raw":int(ml.sum()),"both_raw":int(both.sum()),"cohorts":{}}
    for k,m in masks.items():sup["cohorts"][k]={"pairs":int(m.sum()),"individuals":len(set(d["ids"][m])),"individual_counts_sorted":sorted(Counter(d["ids"][m]).values())}
    return C,L,masks,sup
def design(d,z,grain,name,mask):
    X=d["X"][grain][mask]
    if name in ("A","T0"):return X,0
    X=np.column_stack([X,z[mask,3:6]])
    if name=="B":return X,0
    if name=="P":return np.column_stack([X,z[mask,:2]]),2
    if name=="PA":return np.column_stack([X,z[mask,:3]]),3
    raise ValueError("model")
def train_t(X,y,ids,n,penalty):
    w=v1.wt(ids);mu,sd,Z=v2.design_x(X,w)
    m=fit_t_penalty(Z,y,w,n,penalty)
    return {"mu":mu,"sd":sd,"fit":m}
def predict_t(m,X):
    Z=(X-m["mu"])/m["sd"];clip=float(np.mean(abs(Z)>4))
    return v1.probs(m["fit"],np.clip(Z,-4,4)),clip
def fitset(d,z,tr,alltr,grain,penalty):
    w=v1.wt(d["ids"][tr]);g=d["grids"][grain];c=d["cells"][grain][tr];hist=np.zeros(g["mask"].shape)
    np.add.at(hist,(g["ix"][c],g["iy"][c]),w)
    h=gaussian_filter(hist,4/grain,mode="constant")[g["mask"]];h=.95*h/h.sum()+.05/len(h)
    E=np.bincount(d["yb"][tr],weights=w,minlength=v2.J)+.01;E/=E.sum()
    fits={}
    for name in MODELS[1:]:
        m=alltr if name=="A" else tr;X,n=design(d,z,grain,name,m)
        fits[name]=train_t(X,d["y"][m],d["ids"][m],n,penalty)
    return dict(h=h,E=E,**fits)
def evaluate(d,z,mask,grain,penalty,keep_anchor=False):
    ids=d["ids"];out={};anchor=None
    for mode,ff in v2.folds_for(d).items():
        V=np.full((len(ids),len(MODELS)),np.nan);N=V.copy();H=np.full(len(ids),np.nan);held=np.zeros(len(ids),bool);stops=Counter();rows=[]
        for i,(alltr,allte) in enumerate(ff):
            tr=alltr&mask;te=allte&mask
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not set(ids[alltr]).intersection(ids[te]) and not (held&te).any(),"holdout leakage")
            try:
                m=fitset(d,z,tr,alltr,grain,penalty)
                P=[np.broadcast_to(m["E"],(int(te.sum()),v2.J))];clips={}
                for name in MODELS[1:]:
                    x,_=design(d,z,grain,name,te);p,clips[name]=predict_t(m[name],x);P.append(p)
                b=d["yb"][te]
                V[te]=np.column_stack([-np.log(np.maximum(1e-15,p[np.arange(len(b)),b])) for p in P])
                N[te]=np.column_stack([p[:,:3].sum(1) for p in P]);H[te]=-np.log(m["h"][d["cells"][grain][te]])
            except ValueError as e:stops[str(e)]+=1;continue
            need(np.isfinite(V[te]).all() and np.isfinite(H[te]).all(),"finite")
            held[te]=True;rows.append({"fold":i,"train":int(tr.sum()),"train_individuals":len(set(ids[tr])),"test":int(te.sum()),"test_individuals":len(set(ids[te])),"clip_fraction":clips,"standardized_coefficients":{k:m[k]["fit"]["b"].tolist() for k in MODELS[1:]},"scale":{k:m[k]["fit"]["sd"] for k in MODELS[1:]},"max_gradient":max(m[k]["fit"]["gradient"] for k in MODELS[1:])})
            if keep_anchor and mode=="individual" and anchor is None:
                ix=np.flatnonzero(te);xy=d["xy"][ix,0];j=ix[np.argmin(np.linalg.norm(xy-np.median(xy,axis=0),axis=1))];anchor=(int(j),m,tr.copy())
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops)};continue
        u=sorted(set(ids[held]));W=np.array([V[held&(ids==i)].mean(0) for i in u]);nn=np.array([N[held&(ids==i)].mean(0) for i in u]);h=float(np.mean([H[held&(ids==i)].mean() for i in u]))
        observed=float(np.mean([(d["y"][held&(ids==i)]<0).mean() for i in u]));rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)));gains={}
        for a,b in [("B","P"),("B","PA"),("P","PA"),("T0","B"),("T0","P"),("A","P"),("E","P")]:
            x=W[:,MODELS.index(a)]-W[:,MODELS.index(b)];gains[a+"_minus_"+b]={"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(u)}
        coverage=float(held.sum()/mask.sum());support=coverage==1 if mode=="individual" else coverage>=.7 and len(u)>=5
        c=gains["B_minus_P"];passed=support and c["gain"]>0 and c["interval"][0]>0 and c["positive"]>=math.ceil(2*len(u)/3)
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","pairs":int(held.sum()),"individuals":len(u),"coverage":coverage,"vertical_loss":dict(zip(MODELS,W.mean(0).tolist())),"horizontal_loss":h,"joint_loss":dict(zip(MODELS,(W.mean(0)+h).tolist())),"gains":gains,"observed_negative":observed,"predicted_negative":dict(zip(MODELS,nn.mean(0).tolist())),"feature_gate":bool(passed),"folds":rows,"stops":dict(stops)}
    return out,anchor
def map_out(d,z,anchor,out,status):
    j,m,tr=anchor;g=d["grids"][2];vel=g["vel"];off=vel*d["dt"][j]
    xy=v2.geocenter(np.repeat(d["xy"][j,0][None,:],len(vel),axis=0),off)
    sr={};gs=wall.raster_join(xy,"G",sr)[:,0];good=np.isfinite(gs);need(good.any(),"map terrain")
    a=d["X"][2][j];X=np.column_stack([np.full(len(vel),a[0]),np.full(len(vel),a[1]),np.full(len(vel),a[2]),np.linalg.norm(vel,axis=1),np.full(len(vel),a[4]),gs-a[4]])
    Z=z[tr];quart=np.quantile(Z[:,:2],[.25,.75],axis=0);nuis=np.median(Z[:,3:6],axis=0)
    # Reduced candidate model uses four base columns plus same nuisance and spectral predictors.
    XS=np.column_stack([d["X"][2][tr,:4],Z[:,3:6],Z[:,:2]])
    reduced=train_t(XS,d["y"][tr],d["ids"][tr],2,.01)
    mass={};support={}
    for s,q in zip(["low","high"],quart):
        pvec=np.r_[nuis,q];full=np.column_stack([X,np.tile(pvec,(len(vel),1))]);red=np.column_stack([X[:,:4],np.tile(pvec,(len(vel),1))])
        p,_=predict_t(reduced,red)
        p[good],_=predict_t(m["P"],full[good])
        mat=m["h"][:,None]*p;need(abs(mat.sum()-1)<1e-12,"mass")
        mass[s]=mat
        sd=Z[:,:2].std(0);sd[sd<1e-9]=1
        ds=np.linalg.norm((Z[:,:2]-q)/sd,axis=1);support[s]={"feature_values":q.tolist(),"nearest_training_standardized_distance":float(ds.min()),"within_half_sd_joint_count":int((np.max(abs((Z[:,:2]-q)/sd),axis=1)<=.5).sum())}
    with (out/"voxel_mass.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["spectral_scenario","east_m","north_m","ground_m","recorded_lo_m","recorded_hi_m","probability"])
        for s,p in mass.items():
            for i in range(len(vel)):
                for k in range(v2.J):w.writerow([s,round(off[i,0],3),round(off[i,1],3),float(gs[i]) if good[i] else "",float(v2.OB[k]),float(v2.OB[k+1]),float(p[i,k])])
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ii,kk=np.meshgrid(np.flatnonzero(good),np.arange(1,v2.J-1),indexing="ij");ii=ii.ravel();kk=kk.ravel();mid=(v2.OB[kk]+v2.OB[kk+1])/2
    view=make_subplots(rows=1,cols=2,specs=[[{"type":"scene"},{"type":"scene"}]],subplot_titles=["Low marginal quartiles","High marginal quartiles"])
    fig=plt.figure(figsize=(12,6));plotted={}
    for a,(s,mat) in enumerate(mass.items()):
        q=mat[ii,kk];o=np.argsort(-q,kind="stable");sel=o[:min(10000,int(np.searchsorted(np.cumsum(q[o]),.95*q.sum())+1))]
        x=off[ii[sel],0]/1000;y=off[ii[sel],1]/1000;zz=gs[ii[sel]]+mid[sel];val=np.log10(np.maximum(q[sel],1e-15));plotted[s]=float(q[sel].sum())
        view.add_trace(go.Scatter3d(x=x,y=y,z=zz,mode="markers",marker=dict(size=3,color=val,colorscale="Viridis",cmin=-7,cmax=-1,showscale=a==1,colorbar=dict(title="log10 mass")),name=s),row=1,col=a+1)
        ax=fig.add_subplot(1,2,a+1,projection="3d");o=np.argsort(val);sc=ax.scatter(x[o],y[o],zz[o],c=val[o],vmin=-7,vmax=-1,s=7)
        ax.scatter(off[good,0]/1000,off[good,1]/1000,gs[good],s=1,c="gray",alpha=.25);ax.set(xlabel="E offset (km)",ylabel="N offset (km)",zlabel="Recorded elevation (m)",title=s);fig.colorbar(sc,ax=ax,shrink=.6)
    title="Hypothetical ACC spectral scenarios; joint transfer "+status
    view.update_layout(title=title,scene=dict(xaxis_title="E offset km",yaxis_title="N offset km",zaxis_title="Recorded elevation m"),scene2=dict(xaxis_title="E offset km",yaxis_title="N offset km",zaxis_title="Recorded elevation m"),margin=dict(l=0,r=0,b=0,t=70))
    view.write_html(out/"voxel_view.html",include_plotlyjs=True);fig.suptitle(title);fig.savefig(out/"voxel_view.png",dpi=160,bbox_inches="tight");plt.close(fig)
    return {"support":support,"nuisance_medians":nuis.tolist(),"grid_cells":len(vel),"anchor_width_m":float(d["dt"][j]*2),"csv_rows":int(sum(x.size for x in mass.values())),"total_variation":float(.5*abs(mass["low"]-mass["high"]).sum()),"horizontal_tv":float(.5*abs(mass["low"].sum(1)-mass["high"].sum(1)).sum()),"distribution":{s:{"mass":float(p.sum()),"recorded_negative":float(p[:,:3].sum()),"recorded_ge100":float(p[:,5:].sum()),"unlocated":float(p[~good].sum()),"plotted":plotted[s],"height_marginal":p.sum(0).tolist()} for s,p in mass.items()},"terrain_receipt":sr,"transfer_status":status}
def selftest():
    t=np.arange(200)/20.;x=np.column_stack([30*np.sin(2*np.pi*4*t),np.zeros(len(t)),np.zeros(len(t))]);p=feature(x,20)
    need(p[0] and abs(p[1]-4)<1e-10 and p[2]>.95,"synthetic FFT")
    a=[(0,10000000,True,4.,.9,3.,20.),(70000000,80000000,True,4.,.9,3.,20.)]
    tt=np.array([x[0] for x in a]);z=summarize_window(a,tt,0,150000000)
    need(z is not None and z[1]=="all_periodic" and summarize_window(a,tt,-150000000,0) is None,"window containment")
    return {"fft_peak":p[1],"concentration":p[2],"window_check":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"status":"START","estimand":"recorded-height conditional endpoint prediction, concurrent vs preceding acceleration","acceleration":{}}
    try:
        r["synthetic"]=selftest();g=gps_source();r["gps"]=g["receipt"];by,old=full_decode(g,r["acceleration"])
        k,counts=interval_features(g,by);r["candidate_window_counts"]=counts
        _,replay,_=state_keys(g,old);r["v5_candidate_state_replay"]=replay
        expected={"insufficient":1723,"all_periodic":353,"mixed":70,"none_periodic":15}
        r["v5_replay_difference"]={s:replay.get(s,0)-n for s,n in expected.items()}
        need(replay==expected or r["acceleration"]["decoded_duplicate_keys_removed"]>0,"V5 replay unexplained discrepancy")
        sr={};d,status=v2.prep("eidolon",sr);need(d is not None,"V2 support "+status)
        oldr=json.loads((v1.HERE/"v2_eidolon_receipt.json").read_text())
        need(len(d["ids"])==2102 and len(set(d["ids"]))==35 and sr["raw_sha256"]==oldr["raw_sha256"] and sr["height_reference_diagnostics"]["exact_counts"]==oldr["height_reference_diagnostics"]["exact_counts"],"V2 replay")
        C,L,masks,sup=join(d,k);r["support"]=sup;r["settings"]=[];anchor=None
        for name,z,mask in [("concurrent",C,masks["concurrent"]),("both_concurrent",C,masks["both"]),("both_preceding",L,masks["both"])]:
            if mask.sum()<150 or len(set(d["ids"][mask]))<8:r["settings"].append({"cohort":name,"status":"SUPPORT_STOP"});continue
            for grain,penalty in [(2,.01),(4,.01),(1,.01),(2,.1)]:
                res,anc=evaluate(d,z,mask,grain,penalty,name=="concurrent" and grain==2 and penalty==.01)
                r["settings"].append({"cohort":name,"grain":grain,"penalty":penalty,"validation":res})
                if anc is not None:anchor=anc
        gates={}
        for name in ["concurrent","both_concurrent","both_preceding"]:
            ss=[x for x in r["settings"] if x["cohort"]==name and "validation" in x]
            if not ss:gates[name]=False;continue
            main=ss[0]["validation"];gates[name]=all(main.get(k,{}).get("feature_gate",False) for k in ["individual","joint"]) and all(x["validation"].get(k,{}).get("status")=="SCORED" and x["validation"][k]["gains"]["B_minus_P"]["gain"]>0 for x in ss for k in ["individual","joint"])
        r["robust_gates"]=gates
        main=next((x["validation"] for x in r["settings"] if x["cohort"]=="concurrent" and x.get("grain")==2 and x.get("penalty")==.01),{})
        if anchor is not None and main.get("individual",{}).get("status")=="SCORED":
            r["map"]=map_out(d,C,anchor,a.out,"PASS" if gates["concurrent"] else "FAIL");r["status"]="V6_SCENARIO_MAP_GENERATED"
        else:r["status"]="V6_SUPPORT_OR_VALIDATION_COMPLETE_NO_MAP"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    v1.write(a.out/"receipt.json",r);print("GPS_3D_V6_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
