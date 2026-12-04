"""FD28: source replay and constrained counterfactual community nulls."""
import pathlib,sys
src=pathlib.Path(__file__).resolve().parents[1]/"fd26"/"run_fd26.py"
prefix=src.read_text().split("rows=[];G=[];ret=[];direct=0;err=0.")[0]
assert prefix.endswith('exec(compile(ast.Module(body=nodes,type_ignores=[]),"fd24_kernel","exec"),globals())\n')
exec(compile(prefix,str(src),"exec"),globals())
from scipy.cluster.hierarchy import linkage,cut_tree
from scipy.spatial.distance import squareform
OUT=pathlib.Path("fd28_out");OUT.mkdir(exist_ok=True)
panel=int(sys.argv[2]);req(panel in (1,2),"panel")
PINS["fd27-crossed-composition-geometry.zip"]="8ee5046b0bc5789ec0a318a000b469ffb1dcc1595af94acecca2b888e7aceacb"
PINS["fd26-reconstructed-metrics.zip"]="bd8ba7dd1cd32ba47b37f8157c83d19d0b20f5152e4fd685b34bd8f2e33109a6"
with pin("fd26-reconstructed-metrics.zip") as z:f=pd.read_csv(io.BytesIO(member(z,"reconstructed_cells.csv")))
with pin("fd27-crossed-composition-geometry.zip") as z:
    a=arr(member(z,"standardized_metrics.npz"))
    sample=pd.read_csv(io.BytesIO(member(z,"sampled_cells.csv")))
req(len(f)==1925 and f.cell.is_unique and np.array_equal(a["cell"],f.cell),"cell archive")
req(list(a["geometries"])==["annual_actual","local_25pct","common_25_to_18_75"] and list(a["scenarios"])==sc and list(a["conditions"])==conds and list(a["domains"])==domains and list(a["metrics"])==metrics,"axis archive")
fidx=cmeta.reset_index(names="cindex").set_index("cell",verify_integrity=True)
ix=fidx.loc[f.cell,"cindex"].to_numpy();roster=C[ix]
req(np.array_equal(roster.sum(1),f.n_common),"roster sizes")
actual=a["G"][:,2];req(actual.shape==(1925,8,5,4,4),"archive shape")
mat=matrices(np.array([25.]),np.array([18.75]),False)
# Precompute profile mass and joint shape in common geometry, then direct Rao.
J0=q@mat[0];JA=q@mat[1];JB=q@mat[2];JC=q@mat[3]
mass=JB.sum(-1);req(mass>0,"positive retained mass")
def evaluate(ids,perm=None):
    take=ids if perm is None else ids[perm]
    n=len(ids);b=JB[:,take];m0=mass[:,take];d=DD[:,ids][:,:,ids]
    J=np.stack([J0[:,take]/n,JA[:,take]/n,b/m0.sum(1)[:,None,None],b/m0[:,:,None]/n,JC[:,take]/n],axis=1)
    # Same exact original kernel. All scenarios, conditions, domain metrics.
    return calc(J.reshape(-1,n,16),d).reshape(len(sc),5,4,4)
err=0.;checks=0
for i,rr in enumerate(roster):
    w=evaluate(np.flatnonzero(rr));close(w,actual[i])
    good=np.isfinite(w);err=max(err,float(np.max(abs(w[good]-actual[i][good]))));checks+=w.size
req(np.max(actual[:,sc.index("P0_reference"),:,:,2])<1e-10,"P0 archive")
active=np.flatnonzero(roster.any(0));req(len(active)>=100,"active pool")
# Original Brownian covariance yields a phylogenetic-distance proxy.
lookup={s:i for i,s in enumerate(tree["names"])}
ti=[lookup[cn[k]] for k in active];K=tree["cov"][np.ix_(ti,ti)]
pd2=np.diag(K)[:,None]+np.diag(K)[None,:]-2*K
req(pd2.min()>-1e-8,"covariance distance")
PD=np.sqrt(np.maximum(0,(pd2+pd2.T)/2));np.fill_diagonal(PD,0)
TD=DD[3][np.ix_(active,active)].copy();TD=(TD+TD.T)/2;np.fill_diagonal(TD,0)
def cluster(d):
    z=linkage(squareform(d,checks=True),method="average")
    lab=cut_tree(z,n_clusters=12).reshape(-1)
    req(len(set(lab))==12,"cluster count");return lab
P=cluster(PD);T=cluster(TD)
phy=np.full(len(cn),-1,int);trait=phy.copy();phy[active]=P;trait[active]=T;joint=phy*12+trait
regions=sorted(f.region.unique())
regpools={r:np.flatnonzero(roster[f.region.eq(r)].any(0)) for r in regions}
p0=sample[sample.panel==panel].sort_values("position")
req(len(p0)==144 and p0.cell.is_unique,"panel size")
picked=f.reset_index(names="idx").set_index("cell").loc[p0.cell,"idx"].to_numpy()
pr=f.region.to_numpy()[picked];req(np.array_equal(pr,p0.region) and np.array_equal(pr,np.repeat(regions,24)),"panel regions")
rng=np.random.default_rng(20261228+1000*panel)
modes=["R","RP","P","T","PT","Q"];N=49
# Array: mode, draw, cell, scenario, condition, domain
X=np.empty((len(modes),N,len(picked),len(sc),5,4))
mob=np.zeros((len(modes),N,len(picked)));changed=np.zeros_like(mob)
groups={"P":phy,"T":trait,"PT":joint}
pools={name:{int(k):active[lab[active]==k] for k in np.unique(lab[active])} for name,lab in groups.items()}
def draw(ids,mode,r):
    n=len(ids)
    if mode=="R":return np.sort(rng.choice(active,n,replace=False)),None
    if mode=="RP":return np.sort(rng.choice(regpools[r],n,replace=False)),None
    if mode=="Q":return ids,rng.permutation(n)
    labels=groups[mode]
    z=np.sort(np.concatenate([rng.choice(pools[mode][int(k)],int(c),replace=False) for k,c in zip(*np.unique(labels[ids],return_counts=True))]))
    req(np.array_equal(np.sort(labels[z]),np.sort(labels[ids])),"stratum counts")
    return z,None
for j,mode in enumerate(modes):
    for i,k in enumerate(picked):
        ids=np.flatnonzero(roster[k])
        for b in range(N):
            z,perm=draw(ids,mode,pr[i])
            req(len(z)==len(ids) and len(np.unique(z))==len(ids) and np.all(np.isin(z,active)),"draw size/support")
            if mode=="RP":req(np.all(np.isin(z,regpools[pr[i]])),"region pool")
            if perm is None:
                mob[j,b,i]=1-len(np.intersect1d(ids,z))/len(ids);changed[j,b,i]=mob[j,b,i]>0
            else:
                req(np.array_equal(np.sort(perm),np.arange(len(ids))),"Q permutation")
                mob[j,b,i]=np.mean(perm!=np.arange(len(ids)))
                changed[j,b,i]=not np.array_equal(q[:,ids[perm]],q[:,ids])
            w=evaluate(z,perm)
            req(np.max(w[sc.index("P0_reference"),:,:,2])<1e-10,"P0 null")
            X[j,b,i]=w[:,:,:,3]
    print("FD28 mode complete",panel,mode,flush=True)
np.savez_compressed(OUT/"draws.npz",modes=np.array(modes),cell=f.cell.to_numpy()[picked],region=pr,scenarios=np.array(sc),conditions=np.array(conds),domains=np.array(domains),fraction=X,mobility=mob,changed=changed)
pd.DataFrame(dict(species=cn[active],phylo_cluster=phy[active],trait_cluster=trait[active],joint_cluster=joint[active])).to_csv(OUT/"clusters.csv",index=False)
p3=[i for i,s in enumerate(sc) if s.startswith("P3_")]
Y=actual[picked,...,3]
# One common cohort for each mode, across all P3 scenarios/conditions/draws.
# Diet's support varies by null; restrict a single cohort across all modes.
good=np.isfinite(np.take(X,p3,axis=3)).all(axis=(0,1,3,4))&np.isfinite(Y[:,p3]).all(axis=(1,2))
req(good[:,[0,1,3]].all(),"primary finite cohort")
diet=good.all(1)
def regional(a0,valid,which):
    # a0 ends with cell, scenario, condition, domain; axis cell=-4
    z=[]
    for r0 in which:
        ii=np.flatnonzero(valid&(pr==r0))
        z.append(np.take(a0,ii,axis=-4).mean(axis=-4))
    return np.stack(z,axis=-4)
def vecs(a0):
    # input [...,region,scenario,condition,domain], output same except conditions omit baseline.
    b=a0[...,0:1,:];d=a0[...,1:,:]-b
    return 100*d, np.divide(100*d,b,out=np.full_like(d,np.nan),where=b>1e-12)
def fidelity(o,n):
    # o: regions, n: draw x regions. Center within each vector; compare expected null to observed.
    o=np.asarray(o);n=np.asarray(n)
    oc=o-o.mean();nc=n-n.mean(1,keepdims=True);m=nc.mean(0);den=float(oc@oc)
    if den<1e-16 or not np.isfinite(n).all() or not np.isfinite(o).all():return dict(status="UNDEFINED")
    amp=lambda v:float(v@v/den)
    fit=lambda v:float(1-((oc-v)**2).sum()/den)
    ar=[amp(v) for v in nc];fr=[fit(v) for v in nc]
    cor=float(np.corrcoef(oc,m)[0,1]) if np.ptp(m)>1e-12 else None
    return dict(status="DEFINED",amplitude_retention=amp(m),pattern_retention=fit(m),correlation=cor,draw_amp_range=[min(ar),max(ar)],draw_pattern_range=[min(fr),max(fr)],observed_span=float(np.ptp(o)),expected_span=float(np.ptp(n.mean(0))),observed=o.tolist(),expected=n.mean(0).tolist())
rows=[]
for cohort,ds,valid in [("F_A_I3",[0,1,3],good[:,[0,1,3]].all(1)),("all_domains",[0,1,2,3],diet)]:
    which=[r0 for r0 in regions if (valid&(pr==r0)).sum()>=8]
    if len(which)<2:continue
    ov=regional(Y,valid,which);nv=regional(X,valid,which)
    for metric,(o,n) in zip(["delta_pp","relative_percent"],zip(vecs(ov),vecs(nv))):
        for s in p3:
            for k,cond in enumerate(conds[1:]):
                for name,oo,nn in [(domains[d],o[:,s,k,d],n[:,:, :,s,k,d]) for d in ds]+[("A_minus_F",o[:,s,k,1]-o[:,s,k,0],n[:,:,:,s,k,1]-n[:,:,:,s,k,0])]:
                    for j,mode in enumerate(modes):rows.append(dict(panel=panel,cohort=cohort,regions=";".join(which),metric=metric,scenario=sc[s],condition=cond,domain=name,mode=mode,**fidelity(oo,nn[j])))
            for d in ds:
                oo=o[:,s,1,d]-o[:,s,2,d];nn=n[:,:,:,s,1,d]-n[:,:,:,s,2,d]
                for j,mode in enumerate(modes):rows.append(dict(panel=panel,cohort=cohort,regions=";".join(which),metric=metric,scenario=sc[s],condition="B_minus_Beq",domain=domains[d],mode=mode,**fidelity(oo,nn[j])))
D=pd.DataFrame(rows);D.to_csv(OUT/"pattern_retention.csv",index=False)
def clean(x):return json.loads(x.to_json(orient="records"))
mobrows=[]
for j,mode in enumerate(modes):
    for r0 in ["ALL"]+regions:
        use=np.ones(len(pr),bool) if r0=="ALL" else pr==r0
        mobrows.append(dict(mode=mode,region=r0,mean_replaced_or_moved=float(mob[j][:,use].mean()),unchanged_share=float(1-changed[j][:,use].mean())))
# Compact summaries retain all primary scenario sensitivity and both metrics.
primary=D.query("cohort=='F_A_I3' and condition in ['B22','B_eq22','B_minus_Beq'] and domain in ['F','A','I3','A_minus_F']")
cols0=["panel","metric","scenario","condition","domain","mode","status","amplitude_retention","pattern_retention","correlation"]
result=dict(status="COMPLETE_CONDITIONAL_NULLS",panel=panel,cells=len(f),active_species=len(active),replay_checks=checks,max_error=err,draws_per_cell=N,total_evaluations=len(modes)*N*len(picked),regions=regions,regional_pools={r:len(z) for r,z in regpools.items()},cluster_sizes={"phylo":np.bincount(P).tolist(),"trait":np.bincount(T).tolist(),"joint":sorted(np.unique(joint[active],return_counts=True)[1].tolist())},mobility=mobrows,diet_common_cells={r:int((diet&(pr==r)).sum()) for r in regions},reference=clean(primary.query("scenario=='P3_reference'")),sensitivity=clean(primary[cols0]),rows=len(D),limits="Counterfactual conditional nulls; overlapping constraints, no causal decomposition or empirical validation.")
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
# Print compact data in separate line to avoid overly large logs.
short={k:v for k,v in result.items() if k not in ["reference","sensitivity"]}
short["reference"]=clean(primary.query("scenario=='P3_reference' and metric=='delta_pp' and domain in ['F','A','I3']")[cols0])
# Mode-specific min/max and number of improvements over richness-only across six P3 settings.
piv=primary.pivot(index=["metric","scenario","condition","domain"],columns="mode",values="pattern_retention").reset_index()
sen=[]
for key,g in piv.groupby(["metric","condition","domain"]):
    for mode in modes:
        w=g[mode].dropna();vv=g[mode]-g["R"]
        sen.append(dict(zip(["metric","condition","domain"],key))|dict(mode=mode,n=len(w),min=float(w.min()) if len(w) else None,max=float(w.max()) if len(w) else None,better_R=int((vv>0).sum()),greater_RP=int((g[mode]>g["RP"]).sum())))
short["sensitivity_summary"]=sen
print("FD28_RESULT "+json.dumps(short,allow_nan=False),flush=True)
