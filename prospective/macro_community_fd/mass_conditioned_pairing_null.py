"""Body-mass conditioned coherent references on the frozen joint atlas."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import json,hashlib
import numpy as np,pandas as pd,rasterio
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from pyproj import Transformer
from partial_id_vertical_fd import artifact,cap
from joint_trait_pairing_null import bracket,support,selftest
from joint_vertical_capacity import domains
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v10_phylo import tree_source
from acoustic_congeneric_overlap import depth_dist
OUT=Path("mass_conditioned_pairing_null.json")
NREP=199
SEED=20261204
REG=list(REGIONS)
SCHEMES=("family_geo_mass","family_geo_mass_shift","family_geo_size_mass","family_geo_residual","family_geo_size_residual")
METRICS=("acoustic_cap","separate","joint","cost")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("MASS_PAIRING_STAGE",o["status"],flush=True)
def intersect(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])+1e-7
def sub(a,b):
    a=np.asarray(a);b=np.asarray(b)
    return np.stack([a[...,0]-b[...,1],a[...,1]-b[...,0]],axis=-1)
def tails(draw,obs,lower):
    x=np.asarray(draw);a,b=obs
    if lower: definite=x[:,1]<=a;possible=x[:,0]<=b
    else: definite=x[:,0]>=b;possible=x[:,1]>=a
    assert np.all(~definite|possible)
    return [(1+int(definite.sum()))/(1+len(x)),(1+int(possible.sum()))/(1+len(x))]
def fixed(obs):
    return np.array([float(obs)-2e-7,float(obs)+2e-7])
def make_observed(D,i):
    a=fixed(D["acoustic_cap"][i])
    w=np.array([float(D["wing_lower"][i])-2e-7,float(D["wing_upper"][i])+2e-7])
    j=np.array([float(D["w50_joint_lower"][i])-2e-7,float(D["w50_joint_upper"][i])+2e-7])
    cost=np.array([float(D["w50_cost_lower"][i])-2e-7,float(D["w50_cost_upper"][i])+2e-7])
    return np.array([a,(a+w)/2,j,cost]),w
def score_port(p,pf):
    f=pf[p["ids"]];f=f-f.mean()
    var=float(np.mean(f*f))
    if var<=1e-15:
        A=np.zeros(len(f));a=0.;deg=1
    else:
        A=f/np.sqrt(var);a=cap(f)[2];deg=0
    X=np.c_[A,p["W"]]/np.sqrt(2)
    j=np.array(bracket(X));sep=(a+p["wing"])/2
    cost=np.maximum(0.,sub(sep,j))
    assert cost[1]>=cost[0]-1e-12
    assert j[0]<=sep[1]+1e-7
    return np.array([[a,a],sep,j,cost]),deg
def label(*cols):
    return np.array(["|".join(str(x) for x in rr) for rr in zip(*cols)])
def phylo_groups(joint,o):
    pairs=list(combinations(joint,2));trees=tree_source(o)
    assert o["tree_source"]["release_sha256"]=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
    ds=np.array([depth_dist(t,pairs) for t in trees],float);assert ds.shape==(20,len(pairs))
    med=np.median(ds,axis=0);D=squareform(med);np.fill_diagonal(D,0)
    lab=fcluster(linkage(med,method="complete"),20.,criterion="distance")
    diameter=max(float(np.max(D[np.ix_(lab==k,lab==k)])) for k in set(lab))
    assert diameter<=20+1e-8
    o["phylo_blocks"]={"count":len(set(lab)),"max_diameter":diameter,"sizes":sorted(Counter(lab.tolist()).values(),reverse=True),
                         "median_distance_quantiles":np.quantile(med,[0,.25,.5,.75,1]).tolist()}
    return lab
def summarize(obs,draw,weights,mobility,changed,lower_tail=True):
    w=np.asarray(weights,float);w=w/w.sum()
    a=np.einsum("i,imk->mk",w,obs);b=np.einsum("i,rimk->rmk",w,draw)
    n=b.mean(0);g=sub(n,a);mob=float(w@mobility);ch=float(w@changed)
    res={"selected_cells":int((w>0).sum()),"mobile_incidence":mob,"changed_incidence_mean":ch,
         "observed":dict(zip(METRICS,a.tolist())),"null_mean":dict(zip(METRICS,n.tolist())),
         "null_minus_observed":dict(zip(METRICS,g.tolist())),
         "cost_gain_bounds":g[3].tolist(),
         "decomposed_cost_gain_bounds":sub(g[1],g[2]).tolist(),
         "cost_null_midpoint_quantiles":np.quantile(b[:,3,:].mean(1),[.05,.5,.95]).tolist(),
         "tail_rank_status":"DESCRIPTIVE_LOW_MOBILITY" if mob<.2 else "EXPLORATORY_CONDITIONAL_REFERENCE",
         "draw_cost_bounds":b[:,3,:].tolist()}
    assert intersect(res["decomposed_cost_gain_bounds"],res["cost_gain_bounds"])
    if mob>=.2:res["lower_cost_tail_rank_bounds"]=tails(b[:,3,:],a[3],True)
    return res,b[:,3,:],a[3]
def compare(name,a,b):
    # A-B, coherent draw ordering maintained.
    ar,ad,ao=a;br,bd,bo=b
    observed=sub(ao,bo);draw=sub(ad,bd);null=draw.mean(0)
    out={"contrast":name,"observed_gap_bounds":observed.tolist(),"null_mean_gap_bounds":null.tolist(),
         "observed_minus_null_gap_bounds":sub(observed,null).tolist(),
         "null_gap_midpoint_quantiles":np.quantile(draw.mean(1),[.05,.5,.95]).tolist(),
         "mobile_incidence_min":min(ar["mobile_incidence"],br["mobile_incidence"]),
         "draw_gap_bounds":draw.tolist()}
    if out["mobile_incidence_min"]>=.2:
        out["upper_gap_tail_rank_bounds"]=tails(draw,observed,False)
    else:out["tail_rank_status"]="DESCRIPTIVE_LOW_MOBILITY"
    return out
def run_scheme(tag,lab,pf,portfolios,cell_port,regs,obs,seed,mass,raw_sd,fitted=None):
    vals_to_swap=pf if fitted is None else pf-fitted
    is_res=fitted is not None
    groups=[np.flatnonzero(lab==k) for k in sorted(set(lab))]
    ways,mobile=support(vals_to_swap,groups)
    m=np.zeros(len(pf),bool)
    for g in groups:
        if len(np.unique(vals_to_swap[g]))>1:m[g]=True
    assert abs(m.mean()-mobile)<1e-12
    out={"reference_type":"model_based_residual_diagnostic" if is_res else "coarse_mass_stratified_raw_permutation","maximum_group_log2_mass_range":max(float(np.ptp(mass[g]/np.log(2))) for g in groups),"attainable_assignments":str(ways),"movable_species":int(m.sum()),"movable_species_fraction":float(mobile),
         "strata":len(groups),"strata_sizes":sorted([len(x) for x in groups],reverse=True)}
    if not is_res:assert out["maximum_group_log2_mass_range"]<=1+1e-12
    if ways<20 or mobile<.2:out["status"]="GLOBAL_SUPPORT_STOP";return out
    rng=np.random.default_rng(seed);P=[];seen=set()
    for _ in range(NREP):
        q=vals_to_swap.copy()
        for g in groups:q[g]=rng.permutation(vals_to_swap[g])
        assert np.array_equal(np.sort(q),np.sort(vals_to_swap))
        if is_res:q=pf+(q-vals_to_swap)
        assert np.isfinite(q).all()
        seen.add(q.tobytes());P.append(q)
    out["distinct_sampled_vectors"]=len(seen)
    if len(seen)<20:out["status"]="SAMPLED_SUPPORT_STOP";return out
    P=np.asarray(P);chg=np.mean(np.abs(P-pf[None,:])>1e-12,axis=0)
    hz=np.exp(P*raw_sd)
    out["scenario_frequency_min_max_kHz"]=[float(hz.min()),float(hz.max())]
    out["scenario_frequency_outside_10_110_fraction"]=float(np.mean((hz<10-1e-10)|(hz>110+1e-10)))
    V=np.empty((NREP,len(portfolios),4,2));deg=0
    for j,p in enumerate(portfolios):
        cache={}
        for r,q in enumerate(P):
            key=q[p["ids"]].tobytes()
            if key not in cache:cache[key]=score_port(p,q)
            v,d=cache[key];V[r,j]=v;deg+=d
        if (j+1)%100==0:print("MASS_PAIRING_PROGRESS",tag,j+1,len(portfolios),flush=True)
    out["degenerate_acoustic_portfolio_draws"]=int(deg)
    vals=V[:,cell_port,:,:]
    assert np.isfinite(vals).all()
    mobility=np.array([m[p["ids"]].mean() for p in portfolios])[cell_port]
    changed=np.array([chg[p["ids"]].mean() for p in portfolios])[cell_port]
    summaries={}
    for k in ["all",*REG,"other"]:
        w=np.ones(len(regs)) if k=="all" else (regs==k).astype(float)
        if w.sum()>0:summaries[k]=summarize(obs,vals,w,mobility,changed)
    w=np.zeros(len(regs))
    for k in REG:
        mask=regs==k
        assert mask.any();w[mask]=1/mask.sum()
    summaries["six_region_equal"]=summarize(obs,vals,w,mobility,changed)
    out["regions"]={k:v[0] for k,v in summaries.items()}
    out["contrasts_vs_Africa"]={k:compare(k+"-Africa",summaries[k],summaries["Africa"]) for k in ["North_America","Europe","East_Asia"]}
    if is_res:
        # Fitted residual permutations are diagnostics, not exact permutation tests.
        for v in out["regions"].values():
            v.pop("lower_cost_tail_rank_bounds",None);v["tail_rank_status"]="MODEL_BASED_DIAGNOSTIC_NO_RANDOMIZATION_P"
        for v in out["contrasts_vs_Africa"].values():
            v.pop("upper_gap_tail_rank_bounds",None);v["tail_rank_status"]="MODEL_BASED_DIAGNOSTIC_NO_RANDOMIZATION_P"
    out["status"]="COMPLETE"
    return out
def main():
    o={"status":"START","stage":"mass conditioned globally coherent pairing reference",
       "limits":["exploratory, not calibrated altitude or causal allometry","mass-bin null preserves global PF multiset; residual scenarios do not","coarse mass, family and geography not full phylogenetic exchangeability","equal species and domain weights"]}
    try:
        o["selftest"]=selftest()
        g0=artifact(15792579110,"1b8092836ce326489bf283d223f88028b28995c79e2d4935d016948d9fcaab39")
        prev=json.loads(g0.read("global_trait_pairing_null.json"))
        assert prev["status"]=="COMPLETE_GLOBAL_REFERENCE"
        o["previous_global_reference"]={"support":prev["support"],"all":{k:{a:b for a,b in v["regions"]["all"].items() if a!="draw_cost_bounds"} for k,v in prev["schemes"].items() if v["status"]=="COMPLETE"}}
        z=artifact(15788553115,"b72e4d3686956cd16de60270b6a56aaeb67facb6418830b5f4652d5ad8a45f4c")
        old=json.loads(z.read("joint_vertical_capacity.json"));assert old["status"]=="COMPLETE_CERTIFIED_POTENTIAL_ATLAS"
        raw=z.read("joint_vertical_capacity_96km.tif");assert hashlib.sha256(raw).hexdigest()=="5a5247d707065395c02b533cde17d021f06a14653b94cf85aef568bb60780210"
        local=artifact(15789279238,"df1857913a66dd80b11fd4428bd2333db95dd055afebb9e7ac37564eb7bd98fd")
        loc=json.loads(local.read("joint_trait_pairing_null.json"));assert loc["status"]=="COMPLETE_LOCAL_NULL_DIAGNOSTIC"
        at=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
        atm=json.loads(at.read("acoustic_atmosphere_atlas.json"));assert len(atm["species"])==262
        a=source(o);w=wing(o);names,R,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(names)}
        joint=sorted(set(atm["species"])&set(w.index));assert len(joint)==147
        pf0=a.loc[joint,"PF"].to_numpy(float);assert np.array_equal(pf0,np.array([atm["species"][n]["PF_kHz"] for n in joint]))
        traits=np.c_[np.log(pf0),w.loc[joint,"AR"].to_numpy(float),np.log(w.loc[joint,"WL_N_m2"].to_numpy(float))]
        sd=traits.std(0);assert np.allclose(sd,list(old["support"]["global_trait_SD"].values()),rtol=1e-12)
        traits/=sd;pf=traits[:,0].copy()
        meta=pd.read_csv("phylacine/Data/Ranges/Spatial_metadata.csv")
        meta["name"]=meta["Binomial.1.2"].str.strip().str.casefold()
        fam=meta.set_index("name").loc[joint,"Family.1.2"].astype(str).to_numpy()
        gen=np.array([n.split("_")[0] for n in joint])
        J=R[[ix[n] for n in joint]];rich=J.sum(0);full=R.sum(0);N=R.shape[1]
        with rasterio.MemoryFile(raw) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D={n:ds.read(i).ravel() for i,n in enumerate(ds.descriptions,1)}
            mask=D["joint_richness"]!=ds.nodata
        assert mask.sum()==6590 and np.array_equal(D["joint_richness"][mask],rich[mask]) and np.array_equal(D["mapped_richness"][mask],full[mask])
        assert np.allclose(D["joint_coverage"][mask],rich[mask]/full[mask],atol=1e-7,rtol=1e-6)
        rc=np.array(np.unravel_index(np.arange(N),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(N,"other",dtype="U24")
        for r,(l,h,b,top) in REGIONS.items():
            m=(lon>=l)&(lon<=h)&(lat>=b)&(lat<top);assert np.all(reg[m]=="other");reg[m]=r
        rr=REG+["other"];geo=[];size=[]
        for m in J:
            v=np.array([np.sum(m&(reg==r)) for r in rr]);n=int(m.sum());assert n==v.sum() and n>0
            k=int(np.argmax(v));geo.append(rr[k] if v[k]>.5*n else "mixed")
            size.append("small" if n<100 else "medium" if n<1000 else "large")
        o["geography_strata_counts"]=dict(Counter(geo));o["size_strata_counts"]=dict(Counter(size))
        # Use mass from the verified physical wing table, not uncertain cross-source averages.
        mass_g=w.loc[joint,"mass_g_physical"].to_numpy(float)
        assert np.isfinite(mass_g).all() and (mass_g>0).all()
        mass=np.log(mass_g);lm2=mass/np.log(2)
        mb=np.floor(lm2).astype(int);ms=np.floor(lm2+.5).astype(int)
        o["mass_support"]={"source":"physical wing table mass_g_physical","species":len(mass_g),"quantiles_g":np.quantile(mass_g,[0,.25,.5,.75,1]).tolist(),"bin":"fixed octave 1g anchor; half-octave shift sensitivity"}
        # Descriptive common allometric slope conditional on canonical family intercepts.
        F=np.column_stack([fam==k for k in sorted(set(fam))]).astype(float)
        mc=mass-mass.mean();A=np.column_stack([F,mc])
        assert np.linalg.matrix_rank(A)==A.shape[1]
        rawtraits=traits*sd
        fit=np.linalg.lstsq(A,rawtraits,rcond=None)[0];pred=A@fit
        resid=rawtraits-pred
        fitted=pred[:,0]/sd[0]
        o["allometry"]={"family_intercept_count":F.shape[1],"natural_log_mass_slopes":dict(zip(["logPF","AR","logWL"],fit[-1].tolist())),
                         "raw_trait_log_mass_correlations":dict(zip(["logPF","AR","logWL"],[float(np.corrcoef(mass,rawtraits[:,i])[0,1]) for i in range(3)])),
                         "raw_trait_correlation":np.corrcoef(rawtraits,rowvar=False).tolist(),
                         "family_mass_residual_correlation":np.corrcoef(resid,rowvar=False).tolist(),
                         "family_mass_r2":(1-np.sum(resid**2,axis=0)/np.sum((rawtraits-rawtraits.mean(0))**2,axis=0)).tolist()}
        assert np.max(np.abs(A.T@resid))<1e-7
        labs={"family_geo_mass":label(fam,geo,mb),"family_geo_mass_shift":label(fam,geo,ms),
              "family_geo_size_mass":label(fam,geo,size,mb),"family_geo_residual":label(fam,geo),
              "family_geo_size_residual":label(fam,geo,size)}
        rows=loc["rows"];assert len(rows)==485
        portfolios=[];cell_port=[];obs=[];regs=[];seen={};blocks=set();replayerr=0.
        for r in rows:
            i=int(r["cell"]);assert mask[i] and r["region"]==reg[i] and r["richness"]==rich[i]
            assert r["block"]==(rc[i]//5).tolist()
            block=(r["region"],*r["block"]);assert block not in blocks;blocks.add(block)
            m=J[:,i];key=np.packbits(m).tobytes()
            v,wb=make_observed(D,i);obs.append(v);regs.append(r["region"])
            if key not in seen:
                ids=np.flatnonzero(m);A,W=domains(traits[m])
                p={"ids":ids,"W":W,"wing":wb}
                q,_=score_port(p,pf)
                assert all(intersect(x,y) for x,y in zip(q,v)),(i,q.tolist(),v.tolist())
                seen[key]=len(portfolios);portfolios.append(p)
            cell_port.append(seen[key])
        assert len(portfolios)==366
        o["support"]={"joint_species":len(joint),"atlas_cells":int(mask.sum()),"selected_cells":len(rows),"unique_portfolios":len(portfolios),
                      "region_counts":dict(Counter(regs)),"schemes":list(SCHEMES)}
        obs=np.asarray(obs);regs=np.asarray(regs);cell_port=np.array(cell_port)
        assert o["support"]["selected_cells"]==prev["support"]["selected_cells"] and o["support"]["unique_portfolios"]==prev["support"]["unique_portfolios"]
        o["status"]="ROSTER_AND_MASS_VERIFIED";save(o)
        print("MASS_ALLOMETRY",json.dumps({"support":o["mass_support"],"allometry":o["allometry"]},allow_nan=False),flush=True)
        o["schemes"]={}
        for tag in SCHEMES:
            seed=int.from_bytes(hashlib.sha256(f"{SEED}:{tag}".encode()).digest()[:8],"little")
            s=run_scheme(tag,labs[tag],pf,portfolios,cell_port,regs,obs,seed,mass,float(sd[0]),fitted if tag.endswith("_residual") else None);o["schemes"][tag]=s
            o["status"]="SCHEME_"+tag;save(o)
            print("MASS_PAIRING_SCHEME",json.dumps({"scheme":tag,**{k:v for k,v in s.items() if k not in ("regions","contrasts_vs_Africa")},"regions":{k:{a:b for a,b in v.items() if a!="draw_cost_bounds"} for k,v in s.get("regions",{}).items()},"contrasts":{k:{a:b for a,b in v.items() if a!="draw_gap_bounds"} for k,v in s.get("contrasts_vs_Africa",{}).items()}},allow_nan=False),flush=True)
        o["status"]="COMPLETE_MASS_REFERENCE";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:250];save(o);raise
if __name__=="__main__":main()
