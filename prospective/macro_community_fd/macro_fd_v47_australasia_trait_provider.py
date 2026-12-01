"""V47 — physical trait and provider-transfer admission audit, no ecological fit."""
import itertools,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import macro_fd_v46_southern_measured_support as v46
from macro_fd_v42_measured_record_support import sensor_files,aggregate_cells,domain_ok
from macro_fd_v4_global_ranges import wing
from macro_fd_v31_within_landscape_structure import keyhash,src_hash
OUT=Path("v47_australasia_trait_provider.json")
K=["cx","cy"]
G=["provider","yr","bx","by"]
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V47_STAGE="+o["status"],flush=True)
def build_support(o):
    v46.OUT=OUT
    d=v46.extract(o)
    raw=d[d.region=="Australasia"].copy()
    names=raw.groupby("label").specieskey.nunique()
    keys=raw.groupby("specieskey").label.nunique()
    ok=raw.label.str.fullmatch(r"[a-z-]+ [a-z-]+")&raw.label.isin(names[names==1].index)&raw.specieskey.isin(keys[keys==1].index)
    ok&=raw.provider.ne("")&raw.license.isin(["CC_BY_4_0","CC0_1_0","CC_BY_NC_4_0"])&~(raw.roost|raw.captive)
    s=raw[ok].copy()
    assert len(raw)==71753 and len(s)==68746
    ct=s[K].drop_duplicates().sort_values(K).reset_index(drop=True)
    s=s.merge(ct.assign(cell_index=np.arange(len(ct))),on=K,validate="many_to_one")
    xy=ct[K].to_numpy(int);idx=s.cell_index.to_numpy(int)
    domain=domain_ok(xy,1,"gedi")
    assert domain.all()
    o["sources"]={"gedi":{}};o["status"]="DOWNLOAD_GEDI";save(o)
    paths=sensor_files(o,"gedi")
    with rasterio.Env(GDAL_CACHEMAX=256*1024**2):
        with rasterio.open(paths[0]) as a,rasterio.open(paths[1]) as b:
            z,dom,contained,visits=aggregate_cells(a,b,xy,1,"gedi")
    for p in paths:p.unlink()
    assert np.array_equal(dom,domain) and contained.all()
    h,m,f=z.T
    keep=dom&contained&(h>=5)&np.isfinite(m)&(f>=.5)
    d=s[keep[idx]].copy()
    rec=v46.compact_census(d)
    ref=json.loads((ROOT/"V46_SOUTHERN_MEASURED_SUPPORT_RESULT.json").read_text())["regions"]["Australasia"]["support"]["50"]
    for k,v in rec.items():
        if k=="species_support":continue
        if isinstance(v,float):assert abs(v-ref[k])<1e-12,(k,v,ref[k])
        else:assert v==ref[k],(k,v,ref[k])
    assert len(d)==42382 and d[K].drop_duplicates().shape[0]==5263
    o["support_replay"]=rec
    o["window_pixel_visits"]=visits
    eligible=sorted(a["species"] for a in rec["species_support"] if a["pass"])
    assert len(eligible)==26
    return d,eligible
def pair_groups(d,roster):
    f=d.drop_duplicates(["label",*K,*G])
    ids={s:i for i,s in enumerate(roster)}
    rows=[]
    blocks=sorted(set(map(tuple,f[["bx","by"]].to_numpy(int))),key=keyhash)
    providers=sorted(set(f.provider),key=src_hash)
    bi={v:i for i,v in enumerate(blocks)};pi={v:i for i,v in enumerate(providers)}
    for key,z in f.groupby(G,sort=True):
        by={s:set(map(tuple,a[K].to_numpy(int))) for s,a in z.groupby("label",sort=True)}
        for s,t in itertools.combinations(sorted(by),2):
            n=len(by[s])*len(by[t])-len(by[s]&by[t])
            if n:rows.append((ids[s],ids[t],bi[(int(key[2]),int(key[3]))],pi[key[0]],min(n,128)))
    a=np.asarray(rows,dtype=np.int64).reshape(-1,5)
    return a,providers
def fold_status(a,train,test,tag):
    assert not np.any(train&test)
    tr=a[train];te=a[test]
    trsp=set(tr[:,:2].ravel().tolist());tesp=set(te[:,:2].ravel().tolist())
    ntr=int(tr[:,4].sum());nte=int(te[:,4].sum())
    btr=len(set(tr[:,2]));bte=len(set(te[:,2]))
    ok=bool(ntr>=300 and btr>=10 and nte>=10 and bte>=3 and tesp<=trsp)
    return {"fold":tag,"train_pairs":ntr,"test_pairs":nte,"train_blocks":btr,"test_blocks":bte,"train_species":len(trsp),"test_species":len(tesp),"untrained_test_species":len(tesp-trsp),"admitted":ok}
def split_audit(a,providers,mode):
    folds=[];covered=np.zeros(len(a),bool)
    b=a[:,2];p=a[:,3];bf=b%5
    if mode=="spatial":
        configs=[(f"B{k+1}",bf!=k,bf==k) for k in range(5)]
    elif mode=="provider":
        configs=[(f"P{i+1:02d}",p!=i,p==i) for i in range(len(providers))]
    else:
        configs=[(f"P{i+1:02d}_B{k+1}",(p!=i)&(bf!=k),(p==i)&(bf==k)) for i in range(len(providers)) for k in range(5)]
    for tag,tr,te in configs:
        if mode!="provider":assert not set(b[tr])&set(b[te])
        if mode!="spatial":assert not set(p[tr])&set(p[te])
        f=fold_status(a,tr,te,tag);folds.append(f)
        if f["admitted"]:
            assert not np.any(covered&te);covered|=te
    sub=a[covered];total=int(a[:,4].sum())
    return {"folds":folds,"admitted_folds":sum(f["admitted"] for f in folds),"total_folds":len(folds),
            "eligible_pairs":int(sub[:,4].sum()),"coverage":float(sub[:,4].sum()/total) if total else 0.,
            "eligible_providers":len(set(sub[:,3])),"eligible_blocks":len(set(sub[:,2])),
            "eligible_species":len(set(sub[:,:2].ravel()))}
def audit(d,roster):
    d=d[d.label.isin(roster)].copy()
    a,providers=pair_groups(d,roster)
    n=int(a[:,4].sum());ps=len(set(a[:,:2].ravel()));nb=len(set(a[:,2]));npv=len(set(a[:,3]))
    rec={"roster":len(roster),"records":len(d),"cells":len(d[K].drop_duplicates()),
         "groups":len(a),"pairs":n,"participating_species":ps,"participating_blocks":nb,"participating_providers":npv}
    inc=d[["provider","label",*K]].drop_duplicates()
    counts=inc.provider.value_counts()
    largest=sorted(providers,key=lambda s:(-int(counts.get(s,0)),src_hash(s)))[0] if providers else None
    rec["largest_provider_deletion"]=v46.compact_census(d[d.provider!=largest]) if largest is not None else {}
    by=[]
    for i,p in enumerate(providers):
        z=d[d.provider==p];g=a[a[:,3]==i]
        by.append({"provider":f"P{i+1:02d}","largest_by_incidence":p==largest,"records":len(z),
                   "species_cell_incidences":int(counts[p]),"species":int(z.label.nunique()),
                   "cells":len(z[K].drop_duplicates()),"blocks":len(z[["bx","by"]].drop_duplicates()),
                   "pair_groups":len(g),"capped_pairs":int(g[:,4].sum()),"pair_participating_species":len(set(g[:,:2].ravel())),
                   "metadata":{k:int(z[k].sum()) for k in ("acoustic","capture","eventid_present","samplingprotocol_present")}})
    rec["provider_support"]=by
    rec["species_seen_in_multiple_providers"]=int((d.groupby("label").provider.nunique()>=2).sum())
    rec["pair_labels_in_multiple_providers"]=sum(len(v)>=2 for v in _pair_providers(a).values())
    rec["possible_species_pairs"]=len(roster)*(len(roster)-1)//2
    rec["observed_pair_labels"]=len(_pair_providers(a))
    rec["max_provider_record_share"]=max((z["records"] for z in by),default=0)/len(d) if len(d) else None
    rec["max_provider_incidence_share"]=max((z["species_cell_incidences"] for z in by),default=0)/len(inc) if len(inc) else None
    rec["max_provider_capped_pair_share"]=max((z["capped_pairs"] for z in by),default=0)/n if n else None
    rec["splits"]={m:split_audit(a,providers,m) for m in ("spatial","provider","strict")}
    rec["exploratory_gate"]=bool(ps>=20 and n>=5000 and nb>=30 and npv>=4 and rec["splits"]["spatial"]["admitted_folds"]==5 and all(
        rec["splits"][m]["coverage"]>=.8 and rec["splits"][m]["eligible_providers"]>=4 and rec["splits"][m]["eligible_blocks"]>=30 and rec["splits"][m]["eligible_species"]>=20 for m in ("provider","strict")))
    return rec
def _pair_providers(a):
    by={}
    for s,t,_,p,_ in a:by.setdefault((int(s),int(t)),set()).add(int(p))
    return by
def main():
    o={"status":"START","scope":"Australasia trait/provider support only","original_sdm_admitted":False}
    save(o)
    try:
        d,roster=build_support(o)
        o["status"]="TRAITS";save(o)
        w=wing(o);assert len(w)==280
        matched=[s for s in roster if s.replace(" ","_") in w.index]
        o["trait_matches"]=[{"species":s,"complete_physical_wing":s in matched} for s in roster]
        o["geographic_species"]=len(roster);o["matched_physical_species"]=len(matched)
        o["status"]="PROVIDER_SUPPORT";save(o)
        o["cohorts"]={"all_geographic":audit(d,roster),"physical_wing":audit(d,matched)}
        assert o["cohorts"]["all_geographic"]["pairs"]==451449
        o["physical_wing_geographic_gate"]=len(matched)>=20
        o["exploratory_source_transfer_gate"]=bool(len(matched)>=20 and o["cohorts"]["physical_wing"]["exploratory_gate"])
        o["status"]="COMPLETE";save(o)
        print("V47_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
