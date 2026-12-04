"""FD26: reconstruct annual FD from pinned original source archives; no new fit."""
import ast, hashlib, io, json, pathlib, sys, zipfile, importlib.util
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import softmax
from scipy.stats import spearmanr
ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=pathlib.Path("fd26_out")
DATA=pathlib.Path(sys.argv[1])
PINS={
"global-acoustic-traits-329.zip":"81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4",
"fd12-elton-pinned.zip":"808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd",
"fd24-annual-gedi-native.zip":"a5593b9822e4796120838f78cfec29523db5a1cf17bb934418fa30bbbacfa608",
"fd25c-geometry.zip":"e18a8a5de4f1efe09735adc538e91d5d97c95c5f299f0099fa0328ce459fd5a9"}
def req(ok,msg):
    if not np.all(ok): raise ValueError(msg)
def ck(v):req(v,"FD24 kernel invariant")
def close(a,b,tol=1e-10):
    a=np.asarray(a);b=np.asarray(b)
    req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),"close shape/missing")
    req(np.allclose(a,b,atol=tol,rtol=0,equal_nan=True),"close error "+str(np.nanmax(abs(a-b))) if a.size else "close")
def pin(name):
    p=DATA/name;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==PINS[name],"pin "+name)
    z=zipfile.ZipFile(p);req(z.testzip() is None,"CRC "+name);return z
def member(z,name):
    keys=[k for k in z.namelist() if k==name or k.endswith("/"+name)]
    req(len(keys)==1,"member "+name)
    return z.read(keys[0])
def arr(b):
    with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k] for k in z.files}
def dn(d):return d[np.triu_indices(len(d),1)].mean()
# Reuse original source-pinned FD2 geometry/membership, NOT its fit().
spec=importlib.util.spec_from_file_location("fd2",ROOT/"fd2"/"run.py")
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
tr,r,e,tree,obs=m.load_inputs(DATA);names,M,meta=m.membership(r,e,tr,tree)
req(len(names)==245 and len(meta)==5304 and int(M.sum())==93531,"FD2 roster")
rec=json.loads((ROOT/"fd2"/"results"/"receipt.json").read_text())
q=[];sc=list(rec["model_parameters"])
for s in sc:
    p=rec["model_parameters"][s]
    if s=="P0_reference":q.append(np.full((len(names),16),1/16));continue
    train=p["train"];ix={t:i for i,t in enumerate(tree["names"])}
    ti=[ix[t] for t in train];ni=[ix[t] for t in names]
    K=tree["cov"][np.ix_(ti,ti)]
    X=np.column_stack([np.ones(len(names)),tree["cov"][np.ix_(ni,ti)]@np.linalg.inv(K)])
    if s.startswith("P3_"):
        Z=(np.log(tr.loc[names,m.COLS].to_numpy())-np.array(p["mean"]))/np.array(p["sd"])
        X=np.column_stack([X,Z])
    q.append(softmax((X@np.array(p["parameters"]))[:,None]*m.T,axis=1))
Q=np.stack(q);close(Q.sum(-1),np.ones(Q.shape[:2]));ref=sc.index("P3_reference")
fx=np.log(tr[m.COLS]);F=(fx.loc[names].to_numpy()-fx.mean().to_numpy())/fx.std(ddof=0).to_numpy()
DFall=cdist(F,F);old=m.evaluate(M,Q[ref],DFall,F);sel0=M.sum(1)>=5
for k in ("gamma","alpha","beta","fraction"):
    close(np.array(old[k][sel0].mean()),np.array(rec["mean_primary"]["P3_reference_"+k]),1e-8)
print("FD26 FD2 full roster replay passed",flush=True)
with pin("global-acoustic-traits-329.zip") as z:
    b=member(z,"candidate_table.csv");req(hashlib.sha256(b).hexdigest()=="69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74","acoustic member")
ac=pd.read_csv(io.BytesIO(b));norm=lambda s:s.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
ac["species"]=norm(ac.Species);ac=ac.set_index("species");req(len(ac)==329 and ac.index.is_unique,"acoustic roster")
ax=np.log(ac[["PF","Band","Call  Dur"]].to_numpy(float));A=pd.DataFrame((ax-ax.mean(0))/ax.std(0),index=ac.index)
with pin("fd12-elton-pinned.zip") as z:
    el=pd.read_csv(io.BytesIO(member(z,"MamFuncDat.txt")),sep="\t",encoding="latin1")
el=el[el.Scientific.notna()].copy();el["species"]=norm(el.Scientific);el=el.set_index("species")
req(len(el)==5400 and el.index.is_unique,"Elton roster")
cols=["Diet-"+s for s in ["Inv","Vend","Vect","Vfish","Vunk","Scav","Fruit","Nect","Seed","PlantO"]]
ev=el[cols].apply(pd.to_numeric,errors="coerce");abc=ev.notna().all(1)&ev.ge(0).all(1)&ev.le(100).all(1)&ev.sum(1).eq(100)&el["Diet-Certainty"].eq("ABC")
sound=np.isin(names,ac.index);diet=np.isin(names,el.index[abc]);common=sound&diet
req((int(sound.sum()),int(diet.sum()),int(common.sum()))==(153,226,146),"common roster")
sel=sel0&(M[:,common].sum(1)>=5)&(M[:,common].sum(1)/M.sum(1)>=.5)
C=M[sel][:,common];cmeta=meta.loc[sel].reset_index(drop=True);cn=names[common];q=Q[:,common]
req(len(cmeta)==4042 and C.any(0).sum()==145,"FD16 support")
DF=cdist(F[common],F[common]);DA=cdist(A.loc[cn],A.loc[cn])
T=np.sqrt(ev.loc[cn].to_numpy()/100)/np.sqrt(2);DT=cdist(T,T)
D3=(DF/dn(DF)+DA/dn(DA)+DT/dn(DT))/3
DD=np.stack([DF,DA,DT,D3]);domains=["F","A","T","I3"];conds=["baseline20","A22","B22","B_eq22","C22"];metrics=["gamma","alpha","beta","fraction"]
# Exact FD24 native geometry and thresholds.
with pin("fd24-annual-gedi-native.zip") as z:
    b=member(z,"annual_native.npz");req(hashlib.sha256(b).hexdigest()=="fca615b895a55730671029604a1beca16fc4a5f5795da6842412522559d92b44","annual member")
v=arr(b)
for k in ["row","col","region","regions","shape","transform","epsg"]:req(np.array_equal(v[k],e[k]),"native grid "+k)
er=e["transform"];ra=r["transform"];xx=er[2]+(e["col"]+.5)*er[0];yy=er[5]+(e["row"]+.5)*er[4]
keys=np.floor((yy-ra[5])/ra[4]).astype(int)*r["shape"][1]+np.floor((xx-ra[2])/ra[0]).astype(int)
orig=np.isin(keys,cmeta.cell);req(orig.sum()==134003,"original native count")
ok=orig.copy()
for y in [2020,2022]:
    h,s,n=v[f"mean_{y}"],v[f"se_{y}"],v[f"count_{y}"]
    ok&=np.isfinite(h)&(h>0)&(h<=80)&np.isfinite(s)&(s>=0)&np.isfinite(n)&(n>=100)
ok&=v["mean_2020"]>=5;req(ok.sum()==71003,"annual valid")
df=pd.DataFrame({"idx":np.flatnonzero(ok),"cell":keys[ok]})
groups={int(k):d.idx.to_numpy() for k,d in df.groupby("cell")}
# Compile only the original FD24 pure kernel functions, not its top-level script.
tree_ast=ast.parse((ROOT/"fd24"/"run_fd24.py").read_text())
fun={"overlap","matrices","calc","calc_cell"}
nodes=[x for x in tree_ast.body if isinstance(x,ast.FunctionDef) and x.name in fun]
req(len(nodes)==4,"FD24 kernel definitions")
R=np.arange(17)/16;AE=np.arange(17)*5.
exec(compile(ast.Module(body=nodes,type_ignores=[]),"fd24_kernel","exec"),globals())
rows=[];G=[];ret=[];direct=0;err=0.
for i,row in cmeta.iterrows():
    g=groups.get(int(row.cell),np.array([],int))
    if len(g)<5 or len(g)/row.native_cells<.5:continue
    h0=v["mean_2020"][g];h1=v["mean_2022"][g];ids=np.flatnonzero(C[i]);u=q[:,ids];d=DD[:,ids][:,:,ids]
    out=[]
    for rel in [True,False]:
        w,rho,J=calc_cell(u,d,matrices(h0,h1,rel));out.append(w)
        req(np.max(w[sc.index("P0_reference"),:,:,2])<1e-10,"P0 control")
        if rel:close(w[:,0],w[:,1]);rr=rho
        else:close(rho,rr)
        if len(rows)%100==0 and not rel:
            for j,joint in enumerate(J[ref]):
                pp=joint.sum(1);ww=joint.sum(0)
                for t,dd in enumerate(d):
                    ga=float(pp@dd@pp);al=sum(float(joint[:,k]@dd@joint[:,k]/ww[k]) for k in range(16) if ww[k]>0)
                    err=max(err,float(np.max(abs(np.array([ga,al,ga-al])-w[ref,j,t,:3]))));direct+=3
    G.append(np.stack(out,axis=2));ret.append(rr)
    rows.append(dict(cell=int(row.cell),row=int(row.row),col=int(row.col),region=row.region,n_common=len(ids),native_cells=int(row.native_cells),paired_native=len(g),H20=float(h0.mean()),H22=float(h1.mean()),delta=float((h1-h0).mean())))
f=pd.DataFrame(rows);G=np.stack(G);ret=np.stack(ret)
req(len(f)==1925 and f.paired_native.sum()==53793 and G.shape==(1925,8,5,2,4,4),"FD24 reconstructed support")
req(err<1e-10,"direct Rao")
# Cross-check exact archived FD24 aggregates before new gradient scores.
reg=pd.read_csv(ROOT/"fd24"/"results"/"reference_regional.csv")
glob=pd.read_csv(ROOT/"fd24"/"results"/"primary_summary.csv").query("setting=='primary'")
checks=0;maxerr=0.
for old in pd.concat([reg,glob]).itertuples():
    j=conds.index(old.condition);co=["relative","absolute"].index(old.coordinate);d=domains.index(old.domain)
    mask=np.ones(len(f),bool) if old.region=="ALL" else f.region.eq(old.region).to_numpy()
    req(mask.sum()==old.cells,"regional count "+old.region)
    for l,k in enumerate(metrics):
        x=float(np.nanmean(G[mask,ref,j,co,d,l]));y=getattr(old,k)
        maxerr=max(maxerr,abs(x-y));req(abs(x-y)<1e-8,"FD24 replay "+str((old.region,old.condition,k,x,y)));checks+=1
print("FD26 FD24 aggregate replay",checks,maxerr,flush=True)
OUT.mkdir(exist_ok=True)
np.savez_compressed(OUT/"reconstructed_primary_metrics.npz",cell=f.cell.to_numpy(),species=cn,scenarios=np.array(sc),conditions=np.array(conds),coordinate=np.array(["relative","absolute"]),domains=np.array(domains),metrics=np.array(metrics),G=G,retained_mass=ret)
f.to_csv(OUT/"reconstructed_cells.csv",index=False)
with pin("fd25c-geometry.zip") as z:
    p=pd.read_csv(io.BytesIO(member(z,"geometry_overlap.csv")))
p=p[p.geometry_candidate].copy();p=p.merge(f.reset_index(names="idx"),on="cell",how="inner",validate="many_to_one",suffixes=("_pilot","_fd"))
bad=p.region_pilot!=p.region_fd
mismatch=int(bad.sum());p=p[~bad].copy();p["region"]=p.region_fd
p["br"]=p.row//5;p["bc"]=p.col//5
p.to_csv(OUT/"exact_reconstructed_overlap.csv",index=False)
def stat(x,y,baseh,basef,blocks):
    if len(x)<20 or len(np.unique(x))<5 or len(np.unique(blocks))<5:return {"status":"INSUFFICIENT_SUPPORT"}
    if np.ptp(y)<1e-12:return {"status":"CONSTANT_OUTCOME"}
    X=np.column_stack([np.ones(len(x)),x,baseh,basef])
    if np.linalg.matrix_rank(X)<4:return {"status":"RANK_DEFICIENT"}
    slope=lambda z:float(np.linalg.lstsq(X[z],y[z],rcond=None)[0][1]) if np.linalg.matrix_rank(X[z])==4 else np.nan
    loo=np.array([slope(blocks!=b) for b in np.unique(blocks)])
    return dict(status="DESCRIPTIVE",rho=float(spearmanr(x,y).statistic),slope_unadjusted=float(np.polyfit(x,y,1)[0]),slope_adjusted=slope(np.ones(len(x),bool)),loo_min=float(np.nanmin(loo)) if np.isfinite(loo).any() else None,loo_max=float(np.nanmax(loo)) if np.isfinite(loo).any() else None)
def summ(a,b):
    if not len(a):return dict(baseline=None,after=None,delta_pp=None,relative_percent=None)
    x=float(a.mean());y=float(b.mean());return dict(baseline=x,after=y,delta_pp=100*(y-x),relative_percent=100*(y-x)/x if x>1e-12 else None)
summaries=[];grads=[];height=[]
for s in [k for k in range(len(sc)) if sc[k].startswith("P3_")]:
    for co,coord in enumerate(["relative","absolute"]):
        for cohort,ds in [("F_A_I3",[0,1,3]),("all_domains",[0,1,2,3])]:
            valid=np.isfinite(G[:,s,:,co,:,3][:,:,ds]).all(axis=(1,2))
            for region in ["ALL"]+sorted(f.region.unique().tolist()):
                ix=np.flatnonzero(valid&(np.ones(len(f),bool) if region=="ALL" else f.region.eq(region).to_numpy()))
                for j,k in enumerate(conds[1:],1):
                    for d in ds:summaries.append(dict(scenario=sc[s],coordinate=coord,cohort=cohort,region=region,condition=k,domain=domains[d],n=len(ix),**summ(G[ix,s,0,co,d,3],G[ix,s,j,co,d,3])))
            for threshold in [.8,1.,.5]:
                for region,z in p.groupby("region"):
                    z=z[z.pilot_coverage>=threshold-1e-12].copy();z=z[valid[z.idx.to_numpy()]]
                    ix=z.idx.to_numpy();x=z.loss_proxy.to_numpy()*10;blocks=(z.br.astype(str)+":"+z.bc.astype(str)).to_numpy()
                    for j,k in enumerate(conds[1:],1):
                        for d in ds:
                            a=G[ix,s,0,co,d,3];b=G[ix,s,j,co,d,3]
                            grads.append(dict(scenario=sc[s],coordinate=coord,cohort=cohort,region=region,coverage=threshold,condition=k,domain=domains[d],n=len(ix),n_blocks=len(set(blocks)),n_unique_loss=len(np.unique(x)),**summ(a,b),**stat(x,100*(b-a),z.H20_fd.to_numpy(),a,blocks)))
# Independent geometry diagnostic, not a biological response.
for threshold in [.8,1.,.5]:
    for region,z in p.groupby("region"):
        z=z[z.pilot_coverage>=threshold-1e-12];x=z.loss_proxy.to_numpy()
        height.append(dict(coverage=threshold,region=region,n=len(z),loss_min=float(x.min()) if len(x) else None,loss_max=float(x.max()) if len(x) else None,rho_height=float(spearmanr(x,z.delta).statistic) if len(x)>=20 and len(np.unique(x))>=5 and np.ptp(z.delta)>0 else None))
S=pd.DataFrame(summaries);D=pd.DataFrame(grads);S.to_csv(OUT/"domain_scenarios.csv",index=False);D.to_csv(OUT/"continuous_gradients.csv",index=False)
# Compact JSON for durable log capture, all details in CSV.
def clean(df):
    return json.loads(df.to_json(orient="records"))
main=S.query("scenario=='P3_reference' and coordinate=='absolute' and region=='ALL'")
sens=S.query("coordinate=='absolute' and region=='ALL' and cohort=='F_A_I3'").groupby(["condition","domain"]).relative_percent.agg(["min","max"]).reset_index()
gr=D.query("scenario=='P3_reference' and coordinate=='absolute' and coverage==0.8")
result=dict(status="COMPLETE_CONDITIONAL_RECONSTRUCTION",cells=len(f),paired_native=int(f.paired_native.sum()),aggregate_replay_checks=checks,max_aggregate_error=maxerr,direct_checks=direct,max_direct_error=err,overlap_rows=len(p),region_mismatch=mismatch,overlap_by_region={str(k):int(v) for k,v in p.groupby("region").size().items()},height=height,global_reference=clean(main),global_sensitivity=clean(sens),gradient_reference=clean(gr),gradient_rows=len(D),limitations="Source-level aggregate replay, not original ZIP identity. Conditional modeled beta/gamma; no biological FD validation or causal effect.")
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print("FD26_RESULT "+json.dumps(result,allow_nan=False),flush=True)
