"""Fixed acoustic propagation scenarios on mapped potential assemblages; no ecological fit."""
from pathlib import Path
from itertools import product
import json, math
import numpy as np
from pyproj import Transformer
from macro_fd_v34_global_sensory_geography import source, REGIONS, read_ranges
from macro_fd_v5_structure import gedi, edges, check_overlap, weights
from macro_fd_v16_batamp_structure import ENV_HASH
OUT=Path("acoustic_opportunity_scenarios.json")
R0=.1
PRIMARY=(20,60,60)
SCENARIOS=list(product((10,20,30),(30,60,90),(40,60,80)))
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("OPPORTUNITY_STAGE",o["status"],flush=True)
def absorption(f,tc,rh,p=101325.):
    """ISO 9613-1 pure-tone coefficient, f in Hz, RH in percent, Pa."""
    t=tc+273.15;tr=t/293.15;pr=p/101325.
    h=rh*10**(-6.8346*(273.16/t)**1.261+4.6151)/pr
    fo=pr*(24+40400*h*(.02+h)/(.391+h))
    fn=pr*tr**(-.5)*(9+280*h*np.exp(-4.170*(tr**(-1/3)-1)))
    f=np.asarray(f,float)
    return 8.686*f*f*(1.84e-11/pr*np.sqrt(tr)+tr**(-2.5)*(0.01275*np.exp(-2239.1/t)/(fo+f*f/fo)+0.1068*np.exp(-3352./t)/(fn+f*f/fn)))
def loss(d,alpha):
    return 20*np.log10(d/R0)+alpha*(d-R0)
def radius(alpha,budget,paths):
    a=np.asarray(alpha,float);assert (a>=0).all() and paths in (1,2)
    target=budget/paths
    lo=np.full(a.shape,R0);hi=np.full(a.shape,R0*10**(target/20))
    for _ in range(72):
        m=(lo+hi)/2;z=loss(m,a)<target
        lo=np.where(z,m,lo);hi=np.where(z,hi,m)
    r=(lo+hi)/2
    err=np.max(np.abs(paths*loss(r,a)-budget))
    assert err<1e-8 and (r>=R0).all()
    return r
def quant(v):
    return [float(x) for x in np.quantile(v,[0,.1,.25,.5,.75,.9,1])]
def stats(v):
    return {"mean":float(np.mean(v)),"quantiles_0_10_25_50_75_90_100":quant(v)}
def geometry(r,H):
    # Each column is one landscape with hypothetical detector heights.
    h=H[None,:];rr=np.asarray(r,float)[:,None]
    a=np.maximum(0,.2*h-rr);b=np.minimum(h,.2*h+rr)
    c=np.maximum(0,.8*h-rr);d=np.minimum(h,.8*h+rr)
    l=np.maximum(0,b-a)/h;u=np.maximum(0,d-c)/h
    overlap=np.maximum(0,np.minimum(b,d)-np.maximum(a,c))/h
    union=l+u-overlap
    assert np.min(union)>=-1e-10 and np.max(union)<=1+1e-10
    return {"lower_axial":l,"upper_axial":u,"both_axial":overlap,
            "union_axial":union,"blind_axial":1-union,"midpoint_joint_reach":(rr>=.3*h).astype(float)}
def selftest():
    f=np.array([10000.,20000.,40000.,80000.,110000.])
    a=absorption(f,20,60)
    assert (a>0).all() and (np.diff(a)>0).all()
    for p in (1,2):
        r=radius(a,60,p);assert (np.diff(r)<0).all()
        assert np.allclose(radius(np.zeros_like(a),60,p),R0*10**(60/(20*p)))
    g=geometry(np.array([0.,3.,8.,20.]),np.array([10.]))
    assert np.allclose(g["union_axial"].ravel(),[0,1,1,1])
    assert np.allclose(g["both_axial"].ravel(),[0,0,1,1])
    return {"reference_f_khz":(f/1000).tolist(),"alpha_20C_60RH":a.tolist()}
def groups(reg,rc,mask):
    out={}
    for g in (5,10):
        b=np.unique(rc//g,axis=0,return_inverse=True)[1]
        out[str(g)]={"all":weights(reg,b,mask)[mask]}
        for k in sorted(set(reg[mask])):
            ix=(reg[mask]==k)
            z=weights(reg,b,mask&(reg==k))[mask]
            assert abs(z.sum()-1)<1e-9 and (z[~ix]==0).all()
            out[str(g)][k]=z
    return out
def aggregate_cell(data,ws):
    return {g:{k:{label:float(w@x) for label,x in data.items()} for k,w in v.items()} for g,v in ws.items()}
def summarize_support(M,X,reg,rc,mask):
    n=M.sum(0);full=X.sum(0)
    out={}
    for k in sorted(set(reg[mask])):
        q=mask&(reg==k)
        out[k]={"cells":int(q.sum()),"species":int(M[:,q].any(1).sum()),"median_trait_coverage":float(np.median(n[q]/full[q])),
                "blocks5":len(np.unique(rc[q]//5,axis=0)),"blocks10":len(np.unique(rc[q]//10,axis=0))}
    return out
def run_atlas(o,M,X,f,reg,rc,env,H):
    n=M.sum(0);tot=X.sum(0)
    coverage=np.divide(n,tot,out=np.zeros_like(n,float),where=tot>0)
    for tag,cut in (("primary_20pct",.2),("high_50pct",.5)):
        mask=env&np.isin(reg,list(REGIONS))&(n>=5)&(coverage>=cut)
        rec={"cells":int(mask.sum()),"coverage_cut":cut};o["atlas"][tag]=rec
        if not mask.any():continue
        rec["support"]=summarize_support(M,X,reg,rc,mask)
        ws=groups(reg,rc,mask);P=M[:,mask].astype(float);P/=n[mask][None,:]
        height=H[mask];rec["RH98_m"]=stats(height)
        med=float(np.median(f));rec["reference_frequency_khz"]=med
        primary={};scenario={}
        spread={}
        for tc,rh,budget in SCENARIOS:
            key=f"{tc}C_{rh}RH_{budget}dB";alpha=absorption(f*1000,tc,rh)
            mic=radius(alpha,budget,1);echo=radius(alpha,budget,2)
            meda=absorption(np.array([med*1000]),tc,rh)
            ref=float(radius(meda,budget,1)[0])
            geo=geometry(mic,height);common=geometry(np.array([ref]),height)
            data={k:np.sum(P*v,axis=0) for k,v in geo.items()}
            data["common_frequency_blind_axial"]=common["blind_axial"][0]
            data["blind_frequency_minus_common"]=data["blind_axial"]-data["common_frequency_blind_axial"]
            data["mean_mic_radius_m"]=P.T@mic;data["mean_echo_radius_m"]=P.T@echo
            data["mic_radius_sd_m"]=np.sqrt(np.maximum(0,P.T@(mic**2)-data["mean_mic_radius_m"]**2))
            data["echo_radius_sd_m"]=np.sqrt(np.maximum(0,P.T@(echo**2)-data["mean_echo_radius_m"]**2))
            z=aggregate_cell(data,ws)
            scenario[key]=z
            if (tc,rh,budget)==PRIMARY:primary=z
            for k in ["blind_axial","both_axial","mean_mic_radius_m","mean_echo_radius_m"]:
                if k not in spread:spread[k]=[data[k].copy(),data[k].copy()]
                else:
                    spread[k][0]=np.minimum(spread[k][0],data[k]);spread[k][1]=np.maximum(spread[k][1],data[k])
        rec["primary_scenario"]=primary
        rec["all_scenarios"]=scenario
        rec["mean_cellwise_scenario_spread"]=aggregate_cell({k:hi-lo for k,(lo,hi) in spread.items()},ws)
        # No-absorption reference calculated on identical support.
        nom=radius(np.zeros(len(f)),60,1);noe=radius(np.zeros(len(f)),60,2)
        no=geometry(nom,height);d={k:np.sum(P*v,axis=0) for k,v in no.items()}
        d["mean_mic_radius_m"]=P.T@nom;d["mean_echo_radius_m"]=P.T@noe
        rec["no_absorption_60dB"]=aggregate_cell(d,ws)
        print("OPPORTUNITY_ATLAS",tag,json.dumps({"cells":rec["cells"],"support":rec["support"],"primary":primary["5"],"spread":rec["mean_cellwise_scenario_spread"]["5"]},allow_nan=False),flush=True)
def main():
    o={"status":"START","stage":"frequency dependent conditional propagation scenario atlas","limits":["not actual sensory radius or detectability","fixed counterfactual weather and budgets","no clutter/directivity","expert range potential assemblage not observed community","coarse mean RH98 is not plot canopy","no fitting or significance testing"]}
    try:
        o["selftest"]=selftest()
        a=source(o);names,X,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(names)}
        alln=sorted(set(names)&set(a.index));assert len(alln)==301
        pf=a.loc[alln,"PF"].astype(float);ok=pf.between(10,110,inclusive="both")
        nm=list(pf.index[ok]);f=pf.loc[nm].to_numpy();M=X[[ix[n] for n in nm]]
        o["roster"]={"mapped_acoustic":len(alln),"admitted":len(nm),"outside_frequency_domain":int((~ok).sum()),"PF_kHz":stats(f)}
        o["scenarios"]={}
        for tc,rh,budget in SCENARIOS:
            al=absorption(f*1000,tc,rh);mi=radius(al,budget,1);ec=radius(al,budget,2)
            o["scenarios"][f"{tc}C_{rh}RH_{budget}dB"]={"attenuation_dB_per_m":stats(al),"mic_radius_m":stats(mi),"echo_radius_m":stats(ec),"mic_relative_to_no_absorption":stats(mi/(R0*10**(budget/20))),"echo_relative_to_no_absorption":stats(ec/(R0*10**(budget/40)))}
        o["status"]="SPECIES_SCENARIOS_COMPLETE";save(o)
        print("OPPORTUNITY_SPECIES",json.dumps({"roster":o["roster"],"primary":o["scenarios"]["20C_60RH_60dB"]},allow_nan=False),flush=True)
        rc=np.array(np.unravel_index(np.arange(X.shape[1]),shape)).T
        xx=T.c+(rc[:,1]+.5)*T.a;yy=T.f+(rc[:,0]+.5)*T.e
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(xx,yy)
        _,lat0=rev.transform(xx,yy+abs(T.e)/2);_,lat1=rev.transform(xx,yy-abs(T.e)/2)
        reg=np.full(len(rc),"other",dtype="U24")
        for k,(l,r,b,t) in REGIONS.items():
            hit=(lon>=l)&(lon<=r)&(lat>=b)&(lat<t)
            assert (reg[hit]=="other").all();reg[hit]=k
        # Geographic source support prior to GEDI, retained even if access fails.
        n=M.sum(0);tot=X.sum(0);base=(n>=5)&(n>=.2*tot)&np.isin(reg,list(REGIONS))
        w=groups(reg,rc,base);P=M[:,base].astype(float);P/=n[base]
        al=absorption(f*1000,20,60)
        o["range_only_primary"]=aggregate_cell({"mean_mic_radius_m":P.T@radius(al,60,1),"mean_echo_radius_m":P.T@radius(al,60,2)},w)
        o["range_only_support"]=summarize_support(M,X,reg,rc,base)
        o["status"]="RANGE_SCENARIOS_COMPLETE";save(o)
        check_overlap();tx,ty=edges(T,shape)
        o["status"]="GEDI_ACQUISITION";save(o)
        veg,vc=gedi(o,tx,ty)
        assert {k:v["sha256"] for k,v in o["GEDI"]["metrics"].items()}==ENV_HASH
        env=(np.maximum(lat0,lat1)<=51.6)&(np.minimum(lat0,lat1)>=-51.6)&(vc>=.5)&np.isfinite(veg).all(1)&(veg[:,2]>0)&(veg[:,0]>5)&(veg[:,1]>=.3)
        o["atlas"]={};run_atlas(o,M,X,f,reg,rc,env,veg[:,0])
        o["status"]="COMPLETE_CONDITIONAL_SCENARIO_ATLAS";save(o)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:180];save(o);raise
if __name__=="__main__":main()
