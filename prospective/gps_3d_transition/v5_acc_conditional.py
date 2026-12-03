#!/usr/bin/env python3
"""V5: independently observed ACC periodicity-conditioned GPS endpoint distributions."""
import argparse,csv,io,json,hashlib,re,math
from pathlib import Path
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from v4b_acc_join import gps_source, read_chunk, summarize_intervals, sha, ts, norm, SIZE, CHUNK, PREFIX, ACC, v1,v2,pre,wall,need
def read_ranges(starts,header=None):
    need(all(b>=a+CHUNK for a,b in zip(starts[:-1],starts[1:])),"chunk overlap")
    counts=Counter();axes=Counter();freqs=Counter();man=[];bursts={};dups=set();eventids={}
    # executor.map preserves byte order for header verification.
    with ThreadPoolExecutor(max_workers=4) as ex:
        futures=[ex.submit(read_chunk,i,a,a+CHUNK-1) for i,a in enumerate(starts)]
        for fut in futures:
            i,a,b,raw=fut.result();row={"index":i,"start":a,"end":b,"bytes":len(raw),"sha256":sha(raw)}
            lines=raw.split(b"\n")
            if a==0:
                need(sha(raw[:4000000])==PREFIX,"first 4MB prefix mismatch")
                header=next(csv.reader([lines[0].decode("utf-8-sig").rstrip("\r")]))
            need(header is not None,"header")
            ix={norm(x):k for k,x in enumerate(header)}
            req=["event_id","visible","eobs_acceleration_axes","eobs_acceleration_sampling_frequency_per_axis","eobs_accelerations_raw","eobs_start_timestamp","tag_local_identifier","individual_local_identifier"]
            need(all(x in ix for x in req),"ACC schema")
            body=lines[1:] if b==SIZE-1 else lines[1:-1]
            local=Counter()
            for line in body:
                if not line.strip():continue
                local["complete_lines"]+=1
                try:v=next(csv.reader([line.decode("utf-8").rstrip("\r")],strict=True))
                except Exception:local["csv_invalid"]+=1;continue
                if len(v)!=len(header):local["csv_invalid"]+=1;continue
                get=lambda k:v[ix[k]].strip()
                ax=get("eobs_acceleration_axes");axes[ax]+=1
                hz=pre.number(get("eobs_acceleration_sampling_frequency_per_axis"))
                if hz is not None:freqs[str(hz)]+=1
                if get("visible").lower() in pre.FALSE:local["flagged"]+=1;continue
                if re.sub(r"[^A-Z]","",ax.upper())!="XYZ":local["axis_not_exact_xyz"]+=1;continue
                if hz is None or not 10<=hz<=100:local["frequency_out_of_range"]+=1;continue
                t=ts(get("eobs_start_timestamp"));who=get("individual_local_identifier");tag=get("tag_local_identifier");eid=get("event_id")
                if t is None or not pre.present(who) or not pre.present(tag) or not pre.present(eid):local["missing_key"]+=1;continue
                s=get("eobs_accelerations_raw")
                if not re.fullmatch(r"\d+(?:\s+\d+)*",s):local["invalid_raw_vector"]+=1;continue
                x=np.fromstring(s,sep=" ",dtype=np.int32)
                if len(x)%3 or np.any(x<0) or np.any(x>4095) or not 5<=len(x)/3/hz<=30:local["invalid_vector_length_or_range"]+=1;continue
                x=x.reshape(-1,3).astype(float);x-=x.mean(0)
                _,u=np.linalg.eigh(x.T@x);pc=x@u[:,-1]
                p=abs(np.fft.rfft(pc*np.hanning(len(pc))))**2;f=np.fft.rfftfreq(len(pc),1/hz);p[0]=0
                if p.sum()>1e-12:
                    pk=int(np.argmax(p));peak=float(f[pk]);power=float(p[abs(f-peak)<=.3].sum()/p.sum())
                else:peak=0.;power=0.
                strong=2<=peak<=8 and power>=.5
                k=(who,tag,t);value=(t,t+round(len(x)/hz*1e6),strong,peak,power)
                if k in bursts:dups.add(k)
                if eid in eventids and eventids[eid]!=k:dups.add(k);dups.add(eventids[eid])
                eventids[eid]=k;bursts[k]=value;local["valid_burst_rows"]+=1
            counts.update(local);row["counts"]=dict(local);man.append(row)
    for k in dups:bursts.pop(k,None)
    by=defaultdict(list)
    for (who,tag,t),v in bursts.items():by[(who,tag)].append(v)
    for k in by:by[k].sort(key=lambda a:a[0])
    r={"status":"BOUNDED_SAMPLE_PARSED","source":ACC,"total_source_bytes":SIZE,"registry_md5_not_rehashed":"0b135d62eb1025d32a767f0dbf063953","actual_downloaded_bytes":sum(a["bytes"] for a in man),"byte_fraction":sum(a["bytes"] for a in man)/SIZE,"chunks":man,"header":header,"counts":dict(counts),"axis_codes":dict(axes),"sampling_rates_hz":dict(freqs),"ambiguous_duplicate_keys":len(dups),"unique_valid_bursts":len(bursts),"individuals":len({k[0] for k in by}),"individual_tag_groups":len(by),"strong_periodic_bursts":sum(x[2] for x in bursts.values()),"peak_quantiles_hz":np.quantile([x[3] for x in bursts.values()],[.05,.5,.95]).tolist() if bursts else [],"concentration_quantiles":np.quantile([x[4] for x in bursts.values()],[.05,.5,.95]).tolist() if bursts else []}
    return by,r,eventids

TRAIN=["A","M","C","F"]
MODS=["E","T0","LG"]
def decode():
    starts=[int(round(i*(SIZE-CHUNK)/9)) for i in range(10)]
    extra=[(a+b)//2 for a,b in zip(starts[:-1],starts[1:])]
    allstarts=sorted(starts+extra)
    need(all(b>=a+CHUNK for a,b in zip(allstarts[:-1],allstarts[1:])),"range overlap")
    orig,r0,e0=read_ranges(starts)
    old=json.loads((v1.HERE/"V4B_ACC_JOIN_RECEIPT.json").read_text())["acceleration"]
    need([a["sha256"] for a in r0["chunks"]]==[a["sha256"] for a in old["chunks"]],"original hashes")
    need(r0["unique_valid_bursts"]==28853 and r0["strong_periodic_bursts"]==1869,"V4B counts")
    more,r1,e1=read_ranges(extra,r0["header"])
    flat={(*k,x[0]):x for k,rows in orig.items() for x in rows}
    other={(*k,x[0]):x for k,rows in more.items() for x in rows}
    dups=set(flat)&set(other)
    for e in set(e0)&set(e1):
        dups.add(e0[e]);dups.add(e1[e])
    flat.update(other)
    for k in dups:flat.pop(k,None)
    by=defaultdict(list)
    for k,x in flat.items():by[k[:2]].append(x)
    for k in by:by[k].sort(key=lambda x:x[0])
    return orig,by,{"original":r0,"additional":r1,"cross_chunk_duplicate_keys":len(dups),"total_bytes":r0["actual_downloaded_bytes"]+r1["actual_downloaded_bytes"],"expanded_unique_bursts":len(flat),"expanded_individuals":len({k[0] for k in by}),"expanded_periodic_bursts":sum(x[2] for x in flat.values())}
def state_keys(g,by):
    es=g["events"];arr={k:np.array([x[0] for x in v],np.int64) for k,v in by.items()};out={};counts=Counter();adj=Counter()
    for a,b in g["pairs"]:
        ea,eb=es[a],es[b];key=(ea["who"],ea["tag"]);t0,t1=ea["t"],eb["t"]
        seq=by.get(key,[]);t=arr.get(key,np.array([],np.int64))
        l=np.searchsorted(t,t0);h=np.searchsorted(t,t1,side="left");found=[v for v in seq[l:h] if v[1]<=t1]
        n=max(2,math.floor((t1-t0)/1e6/60)-1);cover=len(found)>=n
        if cover:
            gaps=[(found[0][0]-t0)/1e6,(t1-found[-1][1])/1e6]+[(y[0]-x[0])/1e6 for x,y in zip(found[:-1],found[1:])]
            cover=max(gaps)<=75
        state="insufficient"
        if cover:
            z=sum(x[2] for x in found)
            state="all_periodic" if z==len(found) else "none_periodic" if z==0 else "mixed"
        counts[state]+=1
        if g["prev"].get(b)!=a:state="nonadjacent"
        adj[state]+=1
        k=(ea["who"],*ea["xy"],*eb["xy"],t1-t0)
        out.setdefault(k,[]).append(state)
    return out,dict(counts),dict(adj)
def join(d,keys):
    state=[];amb=0
    for xy,i,dt in zip(d["xy"],d["ids"],d["dt"]):
        k=(str(i),*xy.ravel(),round(dt*1e6));v=keys.get(k,[])
        if len(v)!=1:state.append("ambiguous");amb+=1
        else:state.append(v[0])
    state=np.array(state);F=state=="all_periodic";C=np.isin(state,["all_periodic","mixed","none_periodic"])
    cnt=Counter(d["ids"][F]);keep=F&np.isin(d["ids"],[i for i,n in cnt.items() if n>=10])
    report={"state_counts":dict(Counter(state)),"ambiguous_keys":amb,"covered":int(C.sum()),"periodic":int(F.sum()),"periodic_individuals":len(cnt),"periodic_counts_per_individual_sorted":sorted(cnt.values()),"eligible_periodic_pairs":int(keep.sum()),"eligible_periodic_individuals":len(set(d["ids"][keep]))}
    return C,keep,report
def fit_models(d,tr,grain,sigma=30):
    m=v2.fit(d,tr,grain,sigma)
    w=v1.wt(d["ids"][tr]);x=d["X"][grain][tr,:4]
    mu,sd,X=v2.design_x(x,w)
    m["S0"]=v1.fit_t(X,d["y"][tr],w);m["smu"]=mu;m["ssd"]=sd
    return m
def predict(d,te,grain,m):
    v,h,_,_=v2.predict(d,te,grain,m)
    return v[:,[0,1,4]],h
def validate(d,C,F,grain):
    ids=d["ids"];out={};anchor=None
    names=[s+"_"+m for s in TRAIN for m in MODS]
    for mode,ff in v2.folds_for(d).items():
        V=np.full((len(ids),len(names)),np.nan);H=np.full_like(V,np.nan);held=np.zeros(len(ids),bool);rows=[];stops=Counter()
        for f,(tr,te) in enumerate(ff):
            tf=tr&F;test=te&F;u=set(ids[tf]);same=np.isin(ids,list(u))
            if tf.sum()<50 or len(u)<5 or test.sum()<10:stops["support"]+=1;continue
            need(not set(ids[tr]).intersection(ids[test]) and not (held&test).any(),"leakage")
            masks={"A":tr,"M":tr&same,"C":tr&same&C,"F":tf}
            need(all(np.all(~tf|x) for x in masks.values()),"nested training")
            try:
                fits={s:fit_models(d,t,grain) for s,t in masks.items()}
                for i,s in enumerate(TRAIN):
                    v,h=predict(d,test,grain,fits[s]);V[test,3*i:3*i+3]=v;H[test,3*i:3*i+3]=h[:,None]
            except ValueError as e:stops[str(e)]+=1;continue
            need(np.isfinite(V[test]).all() and np.isfinite(H[test]).all(),"finite scores")
            held[test]=True;rows.append({"fold":f,"train_pairs":{s:int(t.sum()) for s,t in masks.items()},"train_individuals":{s:len(set(ids[t])) for s,t in masks.items()},"test_pairs":int(test.sum()),"test_individuals":len(set(ids[test]))})
            if mode=="individual" and anchor is None and grain==2:
                ix=np.flatnonzero(test);x=d["xy"][ix,0];j=ix[np.argmin(np.linalg.norm(x-np.median(x,axis=0),axis=1))];anchor=(int(j),fits)
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops),"folds":rows};continue
        u=sorted(set(ids[held]));W=np.array([V[held&(ids==i)].mean(0) for i in u]);Q=np.array([H[held&(ids==i)].mean(0) for i in u]);R=W+Q
        rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)));gains={}
        for name,a,b in [("C_minus_F_T0","C_T0","F_T0"),("M_minus_F_T0","M_T0","F_T0"),("A_minus_F_T0","A_T0","F_T0"),("F_E_minus_T0","F_E","F_T0"),("C_minus_F_LG","C_LG","F_LG"),("A_minus_F_LG","A_LG","F_LG")]:
            gains[name]={}
            for typ,z in [("vertical",W),("horizontal",Q),("joint",R)]:
                x=z[:,names.index(a)]-z[:,names.index(b)];gains[name][typ]={"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(u)}
        cov=float(held.sum()/F.sum());support=(cov==1 if mode=="individual" else cov>=.7 and len(u)>=5)
        def gate(z):return z["gain"]>0 and z["interval"][0]>0 and z["positive"]>=math.ceil(2*len(u)/3)
        primary=gains["C_minus_F_T0"]
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","pairs":int(held.sum()),"individuals":len(u),"coverage":cov,"vertical_loss":dict(zip(names,W.mean(0).tolist())),"horizontal_loss":dict(zip(names,Q.mean(0).tolist())),"joint_loss":dict(zip(names,R.mean(0).tolist())),"gains":gains,"behavior_gate":bool(support and gate(primary["vertical"]) and gate(primary["joint"])),"folds":rows,"stops":dict(stops)}
    return out,anchor
def make_map(d,anchor,out,status):
    j,fits=anchor;g=d["grids"][2];vel=g["vel"];off=vel*d["dt"][j];xy=v2.geocenter(np.repeat(d["xy"][j,0][None,:],len(vel),axis=0),off)
    sr={};gs=wall.raster_join(xy,"G",sr)[:,0];good=np.isfinite(gs);need(good.any(),"candidate ground")
    a=d["X"][2][j];X=np.column_stack([np.full(len(vel),a[0]),np.full(len(vel),a[1]),np.full(len(vel),a[2]),np.linalg.norm(vel,axis=1),np.full(len(vel),a[4]),gs-a[4]])
    mass={}
    for s in ["C","F"]:
        m=fits[s];p=v1.probs(m["S0"],np.clip((X[:,:4]-m["smu"])/m["ssd"],-4,4))
        p[good]=v1.probs(m["T0"],np.clip((X[good]-m["tmu"])/m["tsd"],-4,4))
        mass[s]=m["h"][:,None]*p
        need(abs(mass[s].sum()-1)<1e-12 and np.max(abs(mass[s].sum(1)-m["h"]))<1e-12,"map normalization")
    with (out/"voxel_mass.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["condition","east_m","north_m","ground_m_egm2008","recorded_height_lo","recorded_height_hi","probability","terrain_model"])
        for s,m in mass.items():
            for i in range(len(vel)):
                for k in range(m.shape[1]):w.writerow([s,round(off[i,0],3),round(off[i,1],3),float(gs[i]) if good[i] else "",float(v2.OB[k]),float(v2.OB[k+1]),float(m[i,k]),"T0" if good[i] else "S0"])
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Plot finite recorded-height categories including below-surface values.
    ii,kk=np.meshgrid(np.flatnonzero(good),np.arange(1,len(v2.OB)-2),indexing="ij");ii=ii.ravel();kk=kk.ravel()
    mid=(v2.OB[kk]+v2.OB[kk+1])/2
    view=make_subplots(rows=1,cols=2,specs=[[{"type":"scene"},{"type":"scene"}]],subplot_titles=["All ACC-covered","All observed bursts periodic"])
    fig=plt.figure(figsize=(12,5.8));plotted={}
    for k,s in enumerate(["C","F"]):
        p=mass[s][ii,kk];o=np.argsort(-p,kind="stable");n=min(10000,int(np.searchsorted(np.cumsum(p[o]),.95*p.sum())+1));sel=o[:n]
        x=off[ii[sel],0]/1000;y=off[ii[sel],1]/1000;z=gs[ii[sel]]+mid[sel];val=np.log10(np.maximum(p[sel],1e-15));plotted[s]=float(p[sel].sum())
        view.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="markers",marker=dict(size=3,color=val,colorscale="Viridis",cmin=-7,cmax=-1,showscale=k==1,colorbar=dict(title="log10 mass")),name=s),row=1,col=k+1)
        view.add_trace(go.Scatter3d(x=off[good,0]/1000,y=off[good,1]/1000,z=gs[good],mode="markers",marker=dict(size=1,color="gray",opacity=.25),name="mapped ground",showlegend=False),row=1,col=k+1)
        ax=fig.add_subplot(1,2,k+1,projection="3d");j0=np.argsort(val)
        sc=ax.scatter(x[j0],y[j0],z[j0],c=val[j0],vmin=-7,vmax=-1,s=7,alpha=.8)
        ax.scatter(off[good,0]/1000,off[good,1]/1000,gs[good],s=1,c="gray",alpha=.3)
        ax.set(xlabel="E offset (km)",ylabel="N offset (km)",zlabel="Recorded elevation (m)",title=["ACC covered","Periodic ACC"][k]);fig.colorbar(sc,ax=ax,shrink=.6)
    title="Conditional recorded-height scenarios; spatial gate "+status
    view.update_layout(title=title,scene=dict(xaxis_title="E offset km",yaxis_title="N offset km",zaxis_title="Recorded elevation m"),scene2=dict(xaxis_title="E offset km",yaxis_title="N offset km",zaxis_title="Recorded elevation m"),margin=dict(l=0,r=0,b=0,t=70))
    view.write_html(out/"voxel_view.html",include_plotlyjs=True);fig.suptitle(title);fig.savefig(out/"voxel_view.png",dpi=160,bbox_inches="tight");plt.close(fig)
    return {"anchor_width_m":float(d["dt"][j]*2),"grid_cells":len(vel),"csv_rows":int(sum(m.size for m in mass.values())),"total_variation":float(.5*abs(mass["C"]-mass["F"]).sum()),"horizontal_tv":float(.5*abs(mass["C"].sum(1)-mass["F"].sum(1)).sum()),"distribution":{s:{"mass":float(m.sum()),"negative_recorded_mass":float(m[:,:3].sum()),"recorded_ge_100_mass":float(m[:,5:].sum()),"unlocated_mass":float(m[~good].sum()),"plotted_mass":plotted[s],"height_marginal":m.sum(0).tolist()} for s,m in mass.items()},"terrain_receipt":sr,"spatial_gate":status}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"status":"START","estimand":"GPS recorded-height endpoint use conditional on observed interval acceleration state","not_prospective_behavior_forecast":True}
    try:
        g=gps_source();r["gps"]=g["receipt"];orig,by,acc=decode();r["acceleration"]=acc
        ko,co,ao=state_keys(g,orig);ke,ce,ae=state_keys(g,by);need(co=={"insufficient":1871,"all_periodic":236,"mixed":45,"none_periodic":9},"V4B interval replay")
        r["original_candidate_states"]=co;r["expanded_candidate_states"]=ce;r["original_adjacent_states"]=ao;r["expanded_adjacent_states"]=ae
        sr={};d,status=v2.prep("eidolon",sr);r["environment_status"]=status
        need(d is not None,"environment support")
        old=json.loads((v1.HERE/"v2_eidolon_receipt.json").read_text())
        need(len(d["ids"])==2102 and len(set(d["ids"]))==35 and sr["raw_sha256"]==old["raw_sha256"] and sr["height_reference_diagnostics"]["exact_counts"]==old["height_reference_diagnostics"]["exact_counts"],"V2 replay")
        _,_,oo=join(d,ko);C,F,ee=join(d,ke);r["original_environment_support"]=oo;r["expanded_environment_support"]=ee
        if F.sum()<150 or len(set(d["ids"][F]))<8:r["status"]="PERIODIC_SUPPORT_STOP"
        else:
            r["settings"]=[]
            for grain in [2,4,1]:
                result,anchor=validate(d,C,F,grain);r["settings"].append({"grain":grain,"validation":result})
                if grain==2:primary_anchor=anchor;primary=result
            r["robust_behavior_gate"]=all(x["validation"].get(k,{}).get("behavior_gate",False) for x in r["settings"] for k in ["individual","joint"])
            if primary_anchor is not None and primary["individual"]["status"]=="SCORED":
                r["map"]=make_map(d,primary_anchor,a.out,"PASS" if primary["joint"].get("behavior_gate",False) else "FAIL")
                r["status"]="V5_CONDITIONAL_MAP_GENERATED"
            else:r["status"]="V5_VALIDATED_PARTIAL_NO_MAP"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:220])
    v1.write(a.out/"receipt.json",r);print("GPS_3D_V5_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
