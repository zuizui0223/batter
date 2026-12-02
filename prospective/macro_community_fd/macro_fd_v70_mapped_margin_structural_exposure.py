"""V70: same-species local contrasts at mapped range margins.
Expert range geometry is not an empirically observed ecological boundary.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,REGIONS,META,blob
from macro_fd_v16_batamp_structure import CLIM_HASH
import macro_fd_v5_structure as v5
import macro_fd_v65_within_pixel_heterogeneity as v65
import macro_fd_v66_range_structural_exposure as v66
import macro_fd_v67_displacement_conditioned_exposure as v67
import macro_fd_v68_local_environment_matched_exposure as v68

OUT=Path("v70_mapped_margin_structural_exposure.json")
REGS=v66.REGS
DESIGNS=v66.DESIGNS
FEATURES=v68.FEATURES
NEIGHBORS=(4,8)
MODES=("matched","unmatched")
METRICS=[f"{k}_{x}" for k in ("margin","interior","difference") for x in ("B","W","F")]
DIAGS=("RMS","maximum_abs_standardized_difference")

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V70_STAGE="+o["status"],flush=True)

def classify(R,ids,rc,reg,shape,nneighbors):
    """Return 0 ineligible, 1 mapped margin, 2 mapped interior; strict land-proxy mask."""
    off=[(-1,0),(0,-1),(0,1),(1,0)]
    if nneighbors==8:off += [(-1,-1),(-1,1),(1,-1),(1,1)]
    assert len(off)==nneighbors
    p=rc[ids];nb=p[:,None,:]+np.array(off)[None,:,:]
    valid=(nb>=0).all(2)&(nb<np.array(shape)[None,None,:]).all(2)
    flat=nb[:,:,0]*shape[1]+nb[:,:,1]
    safe=np.where(valid,flat,0)
    land=R.any(0)
    valid &= land[safe]&(reg[safe]==reg[ids,None])
    good=valid.all(1)
    lab=np.zeros((len(R),len(ids)),np.int8)
    x=np.flatnonzero(good)
    all_present=R[:,safe[x]].all(2)
    lab[:,x]=R[:,ids[x]]*(1+all_present.astype(np.int8))
    assert np.all(lab[:,~good]==0)
    assert np.array_equal(lab[:,good]>0,R[:,ids[good]])
    return lab,good

def adjacent_pairs(ids,coords,good,Z):
    lookup={tuple(c):i for i,c in enumerate(coords)}
    pairs=[]
    for i,c in enumerate(coords):
        if not good[i]:continue
        for off in ((0,1),(1,0)):
            j=lookup.get(tuple(c+off))
            if j is None or not good[j] or not np.array_equal(c//5,coords[j]//5):continue
            assert ids[i]<ids[j]
            pairs.append((i,j))
    a=np.asarray(pairs,dtype=int).reshape(-1,2)
    delta=Z[a[:,0]]-Z[a[:,1]]
    rms=np.sqrt(np.mean(delta*delta,axis=1));mx=np.max(abs(delta),axis=1)
    order=np.lexsort((ids[a[:,1]],ids[a[:,0]],rms))
    a=a[order];rms=rms[order];mx=mx[order]
    assert len(set(map(tuple,a)))==len(a)
    assert np.all(np.abs(coords[a[:,0]]-coords[a[:,1]]).sum(1)==1)
    return a,rms,mx

def oriented(lab,pairs):
    a,b=lab[pairs[:,0]],lab[pairs[:,1]]
    use=(a==1)&(b==2)|(a==2)&(b==1)
    selected=pairs[use].copy()
    swap=a[use]==2
    selected[swap]=selected[swap,::-1]
    assert np.all(lab[selected[:,0]]==1) and np.all(lab[selected[:,1]]==2)
    return use,selected

def greedy(a):
    used=set();keep=[]
    for k,(i,j) in enumerate(a):
        if i in used or j in used:continue
        keep.append(k);used.add(int(i));used.add(int(j))
    keep=np.asarray(keep,int)
    assert len(np.unique(a[keep]))==2*len(keep)
    return keep

def moment_metrics(edge,interior,bg):
    # edge / interior = two component means x two structural variables.
    B,W=bg[1:3];base=np.stack([B,W,B+W])
    e=np.vstack([edge,edge.sum(0)]);i=np.vstack([interior,interior.sum(0)])
    d=e-i
    out=np.vstack([e/base,i/base,d/base])
    assert out.shape==(len(METRICS),2) and np.isfinite(out).all()
    assert np.allclose(out[8],(B*out[6]+W*out[7])/(B+W),atol=1e-10)
    assert np.allclose(out[6:9],out[:3]-out[3:6],atol=1e-10)
    return out

def selftest():
    shape=(12,12);rc=np.array(np.unravel_index(np.arange(144),shape)).T
    reg=np.full(144,"toy");R=np.ones((2,144),bool)
    # species 1 mapped in columns 2..8; one explicit nonland cell.
    R[1]=(rc[:,1]>=2)&(rc[:,1]<=8)
    R[:,0]=False
    ids=np.arange(144);Z=np.zeros((144,2))
    lab,good=classify(R,ids,rc,reg,shape,4)
    k=lambda r,c:r*12+c
    assert lab[1,k(3,2)]==1 and lab[1,k(3,3)]==2
    assert lab[1,k(3,1)]==0 and lab[1,k(0,3)]==0
    assert lab[0,k(1,0)]==0 and not good[k(0,1)]
    # diagonal absence changes only the eight-neighbor label.
    R[1,k(4,4)]=False
    a,_=classify(R,ids,rc,reg,shape,4)
    b,_=classify(R,ids,rc,reg,shape,8)
    assert a[1,k(3,3)]==2 and b[1,k(3,3)]==1
    pairs,rms,mx=adjacent_pairs(ids,rc,good,Z)
    use,p=oriented(lab[1],pairs)
    assert len(p)>0
    take=greedy(p);assert len(take)>0
    rng=np.random.default_rng(20261202)
    y=rng.random((144,2,2));bg=np.stack([np.ones(2),y[:,0].mean(0),y[:,1].mean(0),1+y.sum(1).mean(0)])
    z=moment_metrics(y[p[take,0]].mean(0),y[p[take,1]].mean(0),bg)
    rev=moment_metrics(y[p[take,1]].mean(0),y[p[take,0]].mean(0),bg)
    err=float(np.max(abs(z[6:]+rev[6:])));assert err<1e-12
    return err

def taxsummary(rows,omit=None,compact=False):
    rows=[x for x in rows if x["family"]!=omit]
    if not rows:return None
    p=v68.taxweights(rows)
    y=np.stack([x["metrics"] for x in rows]);mu=np.einsum("i,ijk->jk",p,y)
    out={"species":len(rows),"families":len(set(x["family"] for x in rows)),
         "genera":len(set(x["genus"] for x in rows)),
         "weighted_mean":mu.tolist(),"species_mean":y.mean(0).tolist(),
         "positive_species_rows":(y[:,8]>0).sum(0).tolist()}
    if not compact:
        out.update(species_quantiles=np.quantile(y,[0,.25,.5,.75,1],axis=0).tolist(),
            pair_count_quantiles=np.quantile([x["pairs"] for x in rows],[0,.25,.5,.75,1]).tolist(),
            diagnostics=dict(zip(DIAGS,(p@np.stack([x["diagnostics"] for x in rows])).tolist())),
            signed_covariate_difference=(p@np.stack([x["signed"] for x in rows])).tolist(),
            absolute_covariate_difference=(p@np.stack([x["absolute"] for x in rows])).tolist())
    return out

def report(by,rows):
    ss=[by[r]["summary"] for r in REGS]
    gate=all(z is not None and z["species"]>=20 and z["families"]>=5 and by[r]["unique_blocks5"]>=10 and by[r]["unique_blocks10"]>=5 for r,z in zip(REGS,ss))
    o={"regional_support_pass":bool(gate),"screen":False}
    if any(z is None for z in ss):return o
    a=np.stack([z["weighted_mean"] for z in ss]);x=a[:,8]
    loo={r:np.delete(x,k,axis=0).mean(0).tolist() for k,r in enumerate(REGS)}
    omit={}
    for f in sorted(set(z["family"] for r in REGS for z in rows[r])):
        s=[taxsummary(rows[r],omit=f,compact=True) for r in REGS]
        omit[f]=np.mean([z["weighted_mean"][8] for z in s],axis=0).tolist() if all(z is not None for z in s) else None
    o.update(aggregate=a.mean(0).tolist(),positive_regions=(x>0).sum(0).tolist(),
        omit_region_difference=loo,omit_family_difference=omit,
        screen=bool(gate and np.all((x>0).sum(0)>=3) and np.all(x.mean(0)>0) and all(np.all(np.array(z)>0) for z in loo.values())))
    return o

def replay(R,rc,reg,eligible,V,family,genus,o):
    prior=json.loads((Path(__file__).parent/"V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json").read_text())
    prev={};v67.evaluate(R,rc,reg,eligible,V,family,genus,prev)
    assert prev["primary_pass"]==prior["primary_pass"]==True
    assert prev["outside_pass"]==prior["outside_pass"]==True
    errs=[]
    for d in DESIGNS:
        a=prev["results"][d];b=prior["results"][d]
        for k in ("primary_short","outside_screen"):
            assert a[k]["screen"]==b[k]["screen"]
            errs.append(v68.diff(a[k]["aggregate"],b[k]["aggregate"]))
        for r in REGS:
            for band in v66.BANDS:
                x=a["regions"][r][band];y=b["regions"][r][band]
                assert (x["species"],x["families"],x["genera"])==(y["species"],y["families"],y["genera"])
                errs.append(v68.diff(x["weighted_mean"],y["weighted_mean"]))
            x=a["outside_short"][r];y=b["outside_short"][r]
            assert (x["candidate_rows"],x["retained_rows"])==(y["candidate_rows"],y["retained_rows"])
            errs.append(v68.diff(x["summary"]["weighted_mean"],y["summary"]["weighted_mean"]))
    assert max(errs)<1e-10
    o["V67_replay"]={"max_relative_error":max(errs),"source_replay":prev["replay"]}

def evaluate(R,rc,reg,shape,eligible,V,clim,cc,vc,family,genus,o):
    prior=json.loads((Path(__file__).parent/"V66_RANGE_STRUCTURAL_EXPOSURE_RESULT.json").read_text())
    result={str(n):{m:{d:{"regions":{}} for d in DESIGNS} for m in MODES} for n in NEIGHBORS}
    rows_all={str(n):{m:{d:{} for d in DESIGNS} for m in MODES} for n in NEIGHBORS}
    active_species=set();nrows=0
    for r in REGS:
        ids=np.flatnonzero(eligible&(reg==r));coords=rc[ids]
        assert len(ids)==prior["support"]["regions"][r]["eligible_cells"]
        m=V[ids][:,[0,3]];b=V[ids,4:6];w=V[ids,6:8];Y=np.stack([b,w],axis=1)
        X=np.c_[clim[ids],np.log1p(V[ids,0]),V[ids,1],np.log1p(V[ids,2]),V[ids,3],V[ids,8:10],cc[ids],vc[ids]]
        assert X.shape[1]==len(FEATURES) and np.isfinite(X).all()
        sd=X.std(0);active=sd>1e-12
        Z=(X[:,active]-X[:,active].mean(0))/sd[active]
        bg={d:v66.moments(m,b,w,v66.weights(coords,d))[0] for d in DESIGNS}
        assert all(np.all(x>0) for x in bg.values())
        roster=[];band_counts=dict.fromkeys(v66.BANDS,0)
        for s in range(len(R)):
            ix=np.flatnonzero(R[s,ids])
            if len(ix)<5 or len(np.unique(coords[ix]//5,axis=0))<3 or len(np.unique(coords[ix]//10,axis=0))<2:continue
            band="short" if len(ix)<32 else "middle" if len(ix)<128 else "long"
            roster.append((s,band));band_counts[band]+=1;active_species.add(s)
        nrows+=len(roster)
        assert band_counts==prior["support"]["regions"][r]["bands"]
        for n in NEIGHBORS:
            lab,good=classify(R,ids,rc,reg,shape,n)
            pairs,rms,mx=adjacent_pairs(ids,coords,good,Z)
            cal=(rms<=.75+1e-12)&(mx<=2.5+1e-12)
            # Literal recount of the first three roster taxa, independent of oriented masks.
            lookup={tuple(c):i for i,c in enumerate(coords)}
            for s,band in roster[:3]:
                slow=[]
                for i,c in enumerate(coords):
                    for h in ((0,1),(1,0)):
                        j=lookup.get(tuple(c+h))
                        if j is None or not np.array_equal(c//5,coords[j]//5):continue
                        if lab[s,i]==1 and lab[s,j]==2:slow.append((i,j))
                        elif lab[s,i]==2 and lab[s,j]==1:slow.append((j,i))
                _,fast=oriented(lab[s],pairs)
                assert set(slow)==set(map(tuple,fast))
            for mode in MODES:
                rows={d:[] for d in DESIGNS};count={"roster":len(roster),"without_transition":0,"without_caliper_pair":0,
                    "fewer_than5_disjoint":0,"fewer_than3_blocks5":0,"fewer_than2_blocks10":0,"admitted":0}
                census=[];all5=set();all10=set();endpoint_set=set()
                for s,band in roster:
                    use,op=oriented(lab[s],pairs)
                    npair=int(use.sum());nc=int((use&cal).sum())
                    mask=cal[use] if mode=="matched" else np.ones(npair,bool)
                    selected=op[mask];ii=np.flatnonzero(use)[mask]
                    k=greedy(selected);a=selected[k];ip=ii[k]
                    b5=set(map(tuple,coords[a[:,0]]//5));b10=set(map(tuple,coords[a[:,0]]//10))
                    census.append([npair,nc,len(a),len(b5),len(b10)])
                    if not npair:count["without_transition"]+=1;continue
                    if not len(selected):count["without_caliper_pair"]+=1;continue
                    if len(a)<5:count["fewer_than5_disjoint"]+=1;continue
                    if len(b5)<3:count["fewer_than3_blocks5"]+=1;continue
                    if len(b10)<2:count["fewer_than2_blocks10"]+=1;continue
                    count["admitted"]+=1;all5.update(b5);all10.update(b10);endpoint_set.update(map(int,ids[a.ravel()]))
                    assert np.all(lab[s,a[:,0]]==1) and np.all(lab[s,a[:,1]]==2)
                    assert np.all(R[s,ids[a]])
                    assert np.all(coords[a[:,0]]//5==coords[a[:,1]]//5)
                    if mode=="matched":assert cal[ip].all()
                    delta=Z[a[:,0]]-Z[a[:,1]]
                    assert np.allclose(np.sqrt(np.mean(delta*delta,axis=1)),rms[ip]) and np.allclose(np.max(abs(delta),axis=1),mx[ip])
                    for d in DESIGNS:
                        p=v66.weights(coords[a[:,0]],d)
                        e=np.einsum("i,iab->ab",p,Y[a[:,0]]);i=np.einsum("i,iab->ab",p,Y[a[:,1]])
                        met=moment_metrics(e,i,bg[d])
                        signed=np.zeros(len(FEATURES));absolute=signed.copy()
                        signed[active]=p@delta;absolute[active]=p@abs(delta)
                        rows[d].append({"family":family[s],"genus":genus[s],"band":band,"pairs":len(a),"metrics":met,
                            "diagnostics":p@np.c_[rms[ip],mx[ip]],"signed":signed,"absolute":absolute})
                assert sum(count[k] for k in count if k!="roster")==len(roster)
                for d in DESIGNS:
                    rowset=rows[d];assert len(rowset)==count["admitted"]
                    rows_all[str(n)][mode][d][r]=rowset
                    result[str(n)][mode][d]["regions"][r]={"census":count,"focal_landproxy_cells":int(good.sum()),
                        "all_adjacent_pairs":len(pairs),"ordinary_environment_caliper_pairs":int(cal.sum()),
                        "unique_blocks5":len(all5),"unique_blocks10":len(all10),"unique_endpoints":len(endpoint_set),
                        "species_pair_census_sum":np.array(census).sum(0).tolist(),
                        "species_pair_census_quantiles":np.quantile(census,[0,.25,.5,.75,1],axis=0).tolist(),
                        "summary":taxsummary(rowset),"bands":{z:taxsummary([x for x in rowset if x["band"]==z],compact=True) for z in v66.BANDS}}
                print("V70_REGION",r,n,mode,count["admitted"],len(roster),flush=True)
        o["results"]=result;save(o)
    assert len(active_species)==581 and nrows==668
    for n in NEIGHBORS:
        for mode in MODES:
            for d in DESIGNS:
                z=result[str(n)][mode][d];z["assessment"]=report(z["regions"],rows_all[str(n)][mode][d])
    o["roster"]={"species":len(active_species),"species_region_rows":nrows}
    o["results"]=result
    o["primary_pass"]=all(result["4"]["matched"][d]["assessment"]["screen"] for d in DESIGNS)
    o["eight_neighbor_pass"]=all(result["8"]["matched"][d]["assessment"]["screen"] for d in DESIGNS)

def main():
    o={"status":"START","scope":"Mapped range-margin minus adjacent interior fine structural exposure; not empirical range limits",
       "V69_commit":"25b5f08f9cb85c02432dbae0fef78875253299ab","metric_order":METRICS,"axis_order":list(v66.AXES),"feature_order":FEATURES,
       "pair_census_order":["transition_pairs","caliper_pairs","disjoint_pairs","blocks5","blocks10"]}
    save(o)
    try:
        o["toy_error"]=selftest()
        names,R,shape,crs,T=read_ranges(o);assert len(names)==1141 and int((R.sum(0)>0).sum())==15206
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        family=np.array([fam[n] for n in names]);assert len(set(family))==20
        genus=np.array([n.split("_")[0] for n in names])
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        pj=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        tx,ty=v5.edges(T,shape)
        o["status"]="CLIMATE";save(o);clim,cc=v5.climate(o,tx,ty);assert o["climate"]["sha256"]==CLIM_HASH
        old,oc,V,vc=v65.gedi(o,tx,ty)
        assert o["GEDI"]["original_joint_native_pixels"]==o["GEDI"]["joint_sd_native_pixels"]==749456
        o["status"]="V65_REPLAY";save(o);v66.replay_v65(names,R,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,o)
        eligible=(R.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,REGS)
        assert int(eligible.sum())==2487
        o["status"]="V67_REPLAY";save(o);replay(R,rc,reg,eligible,V,family,genus,o)
        o["status"]="MARGIN_CONTRAST";save(o);evaluate(R,rc,reg,shape,eligible,V,clim,cc,vc,family,genus,o)
        o["status"]="COMPLETE";save(o)
        compact={"status":o["status"],"primary_pass":o["primary_pass"],"eight_neighbor_pass":o["eight_neighbor_pass"],"toy_error":o["toy_error"],"V67_replay":o["V67_replay"],"roster":o["roster"],"metric_order":METRICS,"axis_order":o["axis_order"],"pair_census_order":o["pair_census_order"],
            "results":{n:{mode:{d:{"assessment":x["assessment"],"regions":{r:{**{k:v for k,v in z.items() if k not in ("summary","bands","species_pair_census_quantiles")},"summary":{k:v for k,v in z["summary"].items() if k not in ("species_quantiles","signed_covariate_difference","absolute_covariate_difference")} if z["summary"] else None,"bands":{b:({k:v for k,v in a.items() if k in ("species","families","weighted_mean")} if a else None) for b,a in z["bands"].items()}} for r,z in x["regions"].items()}} for d,x in ds.items()} for mode,ds in ms.items()} for n,ms in o["results"].items()}}
        print("V70_RESULT="+json.dumps(compact,allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
