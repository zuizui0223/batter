"""B59U fixed observed count forecasts and atlas taxon-support sidecar."""
import io,json,hashlib,zipfile,sys
from pathlib import Path
import numpy as np,pandas as pd
import rasterio
from affine import Affine
from stage_b59u_count_forecasts import distributions,score
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def emit(k,x):print(k,dump(x),flush=True)
def readz(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");out={}
        for n in ns:
            h=[a for a in z.namelist() if a.endswith(n)];req(len(h)==1,n+" unique");out[n]=z.read(h[0])
        return out
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),float_precision="round_trip",**kw)
T=readz("b59t.zip","c3092ad00474bad26b346cedbf50673e6b441de39b00858400af1c6026e4032f",["capture_rosters.csv","held_predictions.csv.gz","support_plan.json","result.json"])
I=readz("italy.zip","2195700e8c905803e9d1fde72f74beb2b71aeab3eb2c01d555b5a30fcd4b45a7",["conditional_acoustic_rows.csv","result.json"])
A=readz("atlas.zip","61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",["global_native_parent_atlas.csv.gz","result.json","release_verification.json"])
R=readz("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
D=csv(T["capture_rosters.csv"]);old=csv(T["held_predictions.csv.gz"],compression="gzip");plan0=json.loads(T["support_plan.json"]);prior=json.loads(T["result.json"])
req(prior["audit"]["predictions"]==len(old)==2620,"old prediction rows")
req(set(D.arm)==set(plan0),"fixed arms")
arms={}
for k,q in D.groupby("arm"):
    q=q.reset_index(drop=True).copy()
    req(not q.duplicated(["species","panel"]).any() and (q.n==q.low+q.high).all() and (q.n>0).all() and (q.effort_ratio>0).all(),"capture counts")
    req(len(q)==plan0[k]["rows"] and q.species.nunique()==plan0[k]["taxa"] and q.landscape.nunique()==plan0[k]["landscapes"] and q.n.sum()==plan0[k]["captures"],"original roster counts")
    req(sha(q[["species","panel","landscape","country","low","high","effort_ratio"]].to_csv(index=False).encode())==plan0[k]["identity_sha256"],"original identity "+k)
    req(np.allclose(q.p,q.high/q.n) and np.allclose(q.q,(q.high/q.effort_ratio)/(q.low+q.high/q.effort_ratio)),"recorded proportion identity")
    arms[k]=q
p=arms["primary"];req(len(p)==135 and p.species.nunique()==23 and p.landscape.nunique()==14 and p.n.sum()==6474,"primary census")
F=csv(I["conditional_acoustic_rows.csv"]);s=json.loads(I["result.json"])["support"]["primary_group"]["labels"]
F=F[F.label.isin(s)].rename(columns={"label":"species","plot":"landscape","ground":"low","canopy":"high","total":"n","y":"p"}).copy()
F["panel"]=F.landscape;F["country"]="Italy";F["effort_ratio"]=1.
req(len(F)==100 and F.species.nunique()==6 and F.landscape.nunique()==19 and (F.n==F.high+F.low).all(),"Italian source")
# Exact previously observed holdout target keys, no newly selected rows.
cases={};support={}
for tag,q in [*arms.items(),("Italy",F)]:
    modes=["landscape","group"] if tag=="Italy" else ["landscape","country"]
    for mode in modes:
        for exposure in (["raw"] if tag=="Italy" else ["raw","nominal"]):
            metric="p_n" if exposure=="raw" else "q_n"
            k=(tag,mode,exposure);v=old[(old.arm==tag)&(old.held_unit==mode)&(old.metric==metric)].copy()
            expected=set(map(tuple,v[["species","panel"]].to_numpy()))
            folds=[]
            for held,te in q.groupby(mode):
                tr=q[q[mode]!=held];req(not set(tr.landscape)&set(te.landscape),"whole landscape exclusion")
                for sp,rows in te.groupby("species"):
                    t=tr[tr.species==sp].copy()
                    if t.landscape.nunique()<(5 if tag=="Italy" else 2):continue
                    for r in rows.itertuples():
                        folds.append((r,t,held))
            actual={(r.species,r.panel) for r,t,held in folds}
            req(len(actual)==len(folds) and actual==expected,"exact B59T held keys "+str(k))
            for r,t,held in folds:
                z=v[(v.species==r.species)&(v.panel==r.panel)].iloc[0]
                req(int(z.n)==int(r.n) and abs(z.p-r.p)<1e-10 and abs(z.effort_ratio-r.effort_ratio)<1e-10 and int(z.train_landscapes)==t.landscape.nunique(),"same held values")
            cases[k]=folds
            support["|".join(k)]={"rows":len(folds),"input_rows":len(q),"taxa":len({r.species for r,t,h in folds}),"landscapes":len({r.landscape for r,t,h in folds}),"countries":len({r.country for r,t,h in folds}),"coverage":len(folds)/len(q)}
save(OUT/"support_plan.json",support);emit("B59U_SUPPORT",support)
pred=[];max_norm=0.;max_equal=0.;max_width=0.
for (arm,mode,exposure),folds in cases.items():
    for r,t,held in folds:
        n,h=int(r.n),int(r.high);d=distributions(t,n,float(r.effort_ratio),exposure)
        model=d["models"];mean=d["mean"]
        max_equal=max(max_equal,max(abs(v["mean_fraction"]-mean) for v in model.values()))
        max_norm=max(max_norm,max(v["normalization_error"] for v in model.values()))
        req(model["M"]["variance_fraction"]>=model["F"]["variance_fraction"]-1e-10,"mixture variance")
        z={"arm":arm,"held_unit":mode,"exposure":exposure,"held":held,"species":r.species,"panel":r.panel,"landscape":r.landscape,"country":r.country,"n":n,"high":h,"p":h/n,"effort_ratio":float(r.effort_ratio),
           "donors":len(t),"donor_landscapes":t.landscape.nunique(),"donor_panels":"|".join(t.panel.astype(str)),"mean":mean,"donor_spread":d["donor_spread"]}
        for name,v in model.items():
            z.update({name+"_"+k:x for k,x in score(v,n,h).items()})
        req(abs(z["F_point_MSE"]-z["M_point_MSE"])<1e-9,"point MSE identity")
        pred.append(z)
P=pd.DataFrame(pred);req(len(P)==len(old),"same total held rows")
P.to_csv(OUT/"held_count_distribution_scores.csv.gz",index=False,compression={"method":"gzip","mtime":0})
metrics=["RPS","log_score","point_MSE","variance"]+[k+str(l) for l in [50,80,95] for k in ["cover","width","mass"]]
models=["F","M","U","V"];cols=[m+"_"+k for m in models for k in metrics]
def summary(q,mode):
    v=q.groupby(["country","landscape","species"])[cols].mean().groupby(level=[0,1]).mean()
    def avg(x):return x.groupby(level=0).mean().mean() if mode=="country" else x.mean()
    a=avg(v);cw=pd.Series(np.average(q[cols].to_numpy(float),axis=0,weights=q.n),index=cols)
    out={"models":{m:{k:float(a[m+"_"+k]) for k in metrics} for m in models},
         "count_weighted":{m:{k:float(cw[m+"_"+k]) for k in metrics} for m in models},"contrasts":{}}
    for f,m in [("F","M"),("F","U"),("U","V"),("M","V")]:
        delta=v[f+"_RPS"]-v[m+"_RPS"];gain=float(a[f+"_RPS"]-a[m+"_RPS"]);loggain=float(a[f+"_log_score"]-a[m+"_log_score"])
        gg=delta.groupby(level=0).mean()
        omit=[float(avg(v.drop(ix))[f+"_RPS"]-avg(v.drop(ix))[m+"_RPS"]) for ix in v.index] if len(v)>1 else []
        omitg=[float(avg(v[v.index.get_level_values(0)!=g])[f+"_RPS"]-avg(v[v.index.get_level_values(0)!=g])[m+"_RPS"]) for g in gg.index] if len(gg)>1 else []
        gate=len(v)>=10 and q.species.nunique()>=15 and gain>0 and loggain>0 and (delta>0).sum()>=2*len(delta)/3 and bool(omit) and min(omit)>0
        if mode=="country":gate &= len(gg)>=3 and (gg>0).sum()>=2*len(gg)/3 and bool(omitg) and min(omitg)>0
        out["contrasts"][f+"_to_"+m]={"RPS_gain":gain,"percent_RPS_gain":100*gain/float(a[f+"_RPS"]) if a[f+"_RPS"]>1e-14 else None,"log_gain":loggain,
              "positive_landscapes":int((delta>0).sum()),"landscapes":len(delta),"positive_countries":int((gg>0).sum()),"countries":len(gg),
              "omit_landscape_range":[min(omit),max(omit)] if omit else None,"omit_country_range":[min(omitg),max(omitg)] if omitg else None,"screen_pass":bool(gate)}
    return out
res={"stage":"B59U conditional observation distributions","height_calibrated":False,"support":support,"arms":{}}
for k,su in support.items():
    tag,mode,exposure=k.split("|");q=P[(P.arm==tag)&(P.held_unit==mode)&(P.exposure==exposure)]
    if not len(q):
        res["arms"][k]={"status":"SUPPORT_STOP"};continue
    r=summary(q,mode)
    gate=su["landscapes"]>=10 and su["taxa"]>=15 and su["coverage"]>=.8 and (mode!="country" or su["countries"]>=3)
    r["status"]="SINGLE_FOREST_DIAGNOSTIC" if tag=="Italy" else "COMPUTED" if gate else "SUPPORT_STOP_DESCRIPTIVE_ONLY"
    for c in r["contrasts"].values():c["screen_pass"] &= r["status"]=="COMPUTED"
    res["arms"][k]=r
    emit("B59U_ARM",{"key":k,"status":r["status"],"RPS":{m:r["models"][m]["RPS"] for m in models},"log":{m:r["models"][m]["log_score"] for m in models},
         "coverage80":{m:r["models"][m]["cover80"] for m in models},"width80":{m:r["models"][m]["width80"] for m in models},
         "contrasts":r["contrasts"] if tag in ["primary","Italy"] else {"F_to_M":r["contrasts"]["F_to_M"]}})
# Attach exact source-label availability, not prediction surfaces, to original atlas.
req(json.loads(A["release_verification.json"])["status"]=="PASS","verified atlas")
G=csv(A["global_native_parent_atlas.csv.gz"],compression="gzip")
req(len(G)==15213 and G.parent_id.is_unique,"original atlas keys")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as z:
    names=z["names"];tr=z["transform"];shape=tuple(z["shape"]);M=np.unpackbits(z["packed"],axis=1,count=51120).astype(bool)
    req(shape==(142,360) and int(z["epsg"])==6933,"exact native grid")
req(len(names)==1141 and len(set(names))==1141 and M.sum()==335117 and M.any(0).sum()==15206,"original range census")
ids=G.parent_id.to_numpy(int);req(np.array_equal(ids,G.row.to_numpy(int)*360+G.col.to_numpy(int)),"grid keys")
base=M[:,ids].sum(0);req(np.array_equal(base,G.mapped_richness),"exact original atlas richness")
hist={"sturnira_lilium","artibeus_jamaicensis","platyrrhinus_helleri","uroderma_bilobatum","tonatia_saurophila","artibeus_gnomus"}
tax=set(p.species);match=tax&set(names);strict=match-hist
p=p.copy();p["historical_label"]=p.species.isin(hist);p["exact_atlas_name"]=p.species.isin(match)
p[["species","landscape","panel","country","low","high","n","effort_ratio","historical_label","exact_atlas_name"]].to_csv(OUT/"empirical_capture_donors.csv",index=False)
ix=np.isin(names,list(match));j=np.isin(names,list(strict));c=M[ix][:,ids].sum(0);s=M[j][:,ids].sum(0)
req((s<=c).all() and (c<=base).all(),"support subset")
G0=G[["parent_id","row","col","lon","lat","mapped_richness","forest_H1_quality"]].copy()
G0["exact_recurrent_capture_taxa"]=c;G0["nonhistorical_recurrent_capture_taxa"]=s
for k,x in [("exact_support_fraction",c),("nonhistorical_support_fraction",s)]:G0[k]=np.divide(x,base,out=np.full(len(base),np.nan),where=base>0)
G0.to_csv(OUT/"atlas_capture_taxon_support.csv.gz",index=False,compression={"method":"gzip","mtime":0})
bcols=["exact_recurrent_capture_taxa","nonhistorical_recurrent_capture_taxa","exact_support_fraction","nonhistorical_support_fraction"]
grid=np.full((len(bcols),51120),-9999.,np.float32)
for i,k in enumerate(bcols):
    v=G0[k].to_numpy(float);ok=np.isfinite(v);grid[i,ids[ok]]=v[ok].astype(np.float32)
grid=grid.reshape((len(bcols),)+shape);f=OUT/"atlas_capture_taxon_support.tif"
with rasterio.open(f,"w",driver="GTiff",width=360,height=142,count=len(bcols),dtype="float32",crs="EPSG:6933",transform=Affine(*tr),nodata=-9999.,compress="deflate") as z:
    z.write(grid);z.update_tags(scope="Exact archived recurrent capture label membership; NOT calibrated spatial vertical use")
    for i,k in enumerate(bcols,1):z.set_band_description(i,k)
with rasterio.open(f) as z:req(np.array_equal(z.read(),grid) and z.crs.to_epsg()==6933 and z.descriptions==tuple(bcols),"support raster readback")
raster={"bands":bcols,"sha256":sha(f.read_bytes()),"finite_pixels":(grid!=-9999).sum((1,2)).tolist()}
forest=G0.forest_H1_quality.eq(1).to_numpy();positive=base>0
res["atlas"]={"exact_matches":len(match),"nonhistorical_matches":len(strict),"unmatched":sorted(tax-match),"historical_exact_names":sorted(match&hist),"donor_taxa":sorted(tax),
 "global_cells_positive":int(positive.sum()),"global_cells_with_any_capture_taxon":int((c>0).sum()),"global_incidences":int(base.sum()),"matched_incidences":int(c.sum()),
 "forest_parents":int(forest.sum()),"forest_cells_with_any_capture_taxon":int((forest&(c>0)).sum()),"forest_incidences":int(base[forest].sum()),"forest_matched_incidences":int(c[forest].sum()),"forest_nonhistorical_incidences":int(s[forest].sum()),"raster":raster}
# Worked examples on full source donor contexts, not spatial predictions.
examples=[]
for name in ["carollia_perspicillata","artibeus_lituratus"]:
    d=p[p.species==name];req(len(d)>0,"predeclared examples")
    for n in [20,100]:
        for exposure in ["raw","nominal"]:
            z=distributions(d,n,1.,exposure)
            examples.append({"species":name,"n":n,"mode":exposure,"mean":z["mean"],"donor_spread":z["donor_spread"],"models":{k:{"variance":v["variance_fraction"],"intervals":v["intervals"]} for k,v in z["models"].items()}})
res["examples"]=examples;res["audit"]={"same_old_prediction_rows":len(P),"max_pmf_normalization_error":max_norm,"max_common_mean_error":max_equal,"support_raster_readback":"PASS"}
res["limits"]="Conditional observation distributions only, assuming donor contexts transferable. No identification of ecological variance versus sampling and detection, no actual height, resource-specific feeding, or atlas-wide vertical occupancy."
save(OUT/"result.json",res);emit("B59U_ATLAS",res["atlas"]);emit("B59U_EXAMPLES",examples);emit("B59U_AUDIT",res["audit"]);print("B59U_DONE",flush=True)
