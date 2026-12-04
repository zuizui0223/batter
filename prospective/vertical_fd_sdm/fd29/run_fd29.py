"""FD29: matched-dose, intact-roster profile correspondence diagnostic."""
import pathlib,sys
src=pathlib.Path(__file__).resolve().parents[1]/"fd28"/"run_fd28.py"
prefix=src.read_text().split("rng=np.random.default_rng(20261228+1000*panel)")[0]
assert 'req(np.array_equal(pr,p0.region)' in prefix
# FD28 init including full source replay, exact cluster and panel geometry.
exec(compile(prefix,str(src),"exec"),globals())
OUT=pathlib.Path("fd29_out");OUT.mkdir(exist_ok=True)
pin_name=f"fd28-nulls-panel-{panel}.zip"
PINS[pin_name]={1:"c640ccb4afb0caf349280219fb9784d8b135db6af117002dc9b1f8068a45211d",2:"ed9e41b1daefe05e0832e9df89dea040f2f4f8577c9fa235d534baf3e8b17e60"}[panel]
with pin(pin_name) as z:
    oldclusters=pd.read_csv(io.BytesIO(member(z,"clusters.csv")))
    # The archived pandas-derived region field has object dtype. Do not unpickle it.
    # Region labels are independently recovered from the pinned FD27 sample/cell keys.
    with np.load(io.BytesIO(member(z,"draws.npz")),allow_pickle=False) as nz:
        required=["cell","scenarios","conditions","domains","fraction","modes","mobility"]
        req(set(required)<=set(nz.files),"FD28 required arrays")
        old={k:nz[k] for k in required}
req(np.array_equal(oldclusters.species,cn[active]),"FD28 species keys")
for name,lab in [("phylo_cluster",phy),("trait_cluster",trait),("joint_cluster",joint)]:
    req(np.array_equal(oldclusters[name],lab[active]),"FD28 cluster "+name)
for k,vals in [("cell",f.cell.to_numpy()[picked]),("scenarios",sc),("conditions",conds),("domains",domains)]:
    req(np.array_equal(old[k],vals),"FD28 archive axis "+k)
req(old["fraction"].shape==(6,49,144,8,5,4),"FD28 draw shape")
oq=old["fraction"][list(old["modes"]).index("Q")]
om=old["mobility"][list(old["modes"]).index("Q")]
# Import only the FD28 pure summary functions, preserving exact original metrics.
from ast import parse,Module,FunctionDef
tree_ast=parse((pathlib.Path(__file__).resolve().parents[1]/"fd28"/"run_fd28.py").read_text());nodes=[n for n in tree_ast.body if isinstance(n,FunctionDef) and n.name in ["regional","vecs","fidelity"]]
req(len(nodes)==3,"FD28 summary kernels")
exec(compile(Module(body=nodes,type_ignores=[]),"fd28_summary_kernel","exec"),globals())
p3=[i for i,s in enumerate(sc) if s.startswith("P3_")]
Y=actual[picked,...,3]
rng=np.random.default_rng(20261229+1000*panel)
N=49
modes=["U","P","T","PT","U_P","Pmax","U_T","Tmax"]
reglabels={"P":phy,"T":trait,"PT":joint}
# global distance matrices in active species order
pos=np.full(len(cn),-1,int);pos[active]=np.arange(len(active))
def parts(ids,labels):
    return [np.flatnonzero(labels[ids]==k) for k in np.unique(labels[ids])] if labels is not None else [np.arange(len(ids))]
def capacity(ids,labels):
    return sum(len(p)//2 for p in parts(ids,labels))
def swap(ids,labels,k):
    pp=[]
    for g in parts(ids,labels):
        a=rng.permutation(g);pp.extend(a[:(len(a)//2)*2].reshape(-1,2).tolist())
    req(len(pp)>=k,"capacity")
    perm=np.arange(len(ids))
    if k:
        for a,b in np.array(pp,int)[rng.choice(len(pp),k,replace=False)]:
            perm[a]=b;perm[b]=a
    req(np.array_equal(np.sort(perm),np.arange(len(ids))) and np.array_equal(perm[perm],np.arange(len(ids))),"transpositions")
    req(np.sum(perm!=np.arange(len(ids)))==2*k,"exact mobility")
    if labels is not None:req(np.array_equal(labels[ids],labels[ids[perm]]),"stratum invariant")
    return perm
# synthetic deterministic checks for capacity and no movement beyond matching pairs
tmp=np.arange(6);lab=np.array([0,0,0,1,1,2])
req(capacity(tmp,lab)==2,"synthetic capacity")
req(np.sum(swap(tmp,lab,2)!=tmp)==4,"synthetic movement")
X=np.empty((len(modes),N,len(picked),len(sc),5,4))
tv=np.zeros((len(modes),N,len(picked),len(sc)))
mov=np.zeros((len(modes),N,len(picked)))
dist=np.zeros((len(modes),N,len(picked),2))
capacity_rows=[];checks_swap=0
for i,k0 in enumerate(picked):
    ids=np.flatnonzero(roster[k0])
    cap={nm:capacity(ids,la) for nm,la in reglabels.items()}
    req(cap["PT"]<=min(cap["P"],cap["T"]) and max(cap.values())<=len(ids)//2,"nested capacity")
    capacity_rows.append(dict(cell=int(f.cell.iloc[k0]),region=pr[i],n=len(ids),P=cap["P"],T=cap["T"],PT=cap["PT"]))
    for j,mode in enumerate(modes):
        label=reglabels.get(mode.replace("max","")) if mode in ["P","T","PT","Pmax","Tmax"] else None
        dose=cap["P"] if mode in ["U_P","Pmax"] else cap["T"] if mode in ["U_T","Tmax"] else cap["PT"]
        for b in range(N):
            perm=swap(ids,label,dose)
            w=evaluate(ids,perm)
            req(np.max(w[sc.index("P0_reference"),:,:,2])<1e-10,"P0")
            # fixed roster implies same gamma in mass-preserving A, equal normalization, C; baseline gamma same.
            close(w[:,[0,1,3,4],:,0],actual[k0][:,[0,1,3,4],:,0])
            X[j,b,i]=w[:,:,:,3]
            tv[j,b,i]=.5*np.abs(q[:,ids]-q[:,ids[perm]]).sum(-1).mean(-1)
            mov[j,b,i]=2*dose/len(ids)
            dist[j,b,i,0]=PD[pos[ids],pos[ids[perm]]].mean()
            dist[j,b,i,1]=TD[pos[ids],pos[ids[perm]]].mean()
            if dose==0:close(w,actual[k0])
            checks_swap+=1
    if i%24==23: print("FD29 cells",panel,i+1,flush=True)
req(np.array_equal(mov[0],mov[1]) and np.array_equal(mov[0],mov[2]) and np.array_equal(mov[0],mov[3]),"common dose exact match")
req(np.array_equal(mov[4],mov[5]) and np.array_equal(mov[6],mov[7]),"capacity dose exact match")
cp=pd.DataFrame(capacity_rows);cp.to_csv(OUT/"capacity.csv",index=False)
np.savez_compressed(OUT/"swaps.npz",modes=np.array(modes),cell=f.cell.to_numpy()[picked],region=np.asarray(pr,dtype=str),scenarios=np.array(sc),conditions=np.array(conds),domains=np.array(domains),fraction=X,moved=mov,q_tv=tv,distances=dist)
# Include original unrestricted full Q solely as reference for the same cells.
allm=modes+["Q_full"]
Xall=np.concatenate([X,oq[None]],axis=0)
good=np.isfinite(np.take(Xall,p3,axis=3)).all(axis=(0,1,3,4))&np.isfinite(Y[:,p3]).all(axis=(1,2))
req(good[:,[0,1,3]].all(),"common finite")
activecells=cp.PT.to_numpy()>0
cohorts=[("all",[0,1,3],good[:,[0,1,3]].all(1)),("active_PT",[0,1,3],activecells&good[:,[0,1,3]].all(1)),("diet",[0,1,2,3],good.all(1))]
rows=[]
for cohort,ds,valid in cohorts:
    which=[r for r in regions if np.sum(valid&(pr==r))>=8]
    if len(which)<2:continue
    ov=regional(Y,valid,which);nv=regional(Xall,valid,which)
    for metric,(o,n) in zip(["delta_pp","relative_percent"],zip(vecs(ov),vecs(nv))):
        for s in p3:
            for k,condition in enumerate(conds[1:]):
                pairs=[(domains[d],o[:,s,k,d],n[:,:,:,s,k,d]) for d in ds]
                pairs.append(("A_minus_F",o[:,s,k,1]-o[:,s,k,0],n[:,:,:,s,k,1]-n[:,:,:,s,k,0]))
                for name,oo,nn in pairs:
                    for j,mode in enumerate(allm):
                        rows.append(dict(panel=panel,cohort=cohort,regions=";".join(which),metric=metric,scenario=sc[s],condition=condition,domain=name,mode=mode,**fidelity(oo,nn[j])))
            for d in ds:
                oo=o[:,s,1,d]-o[:,s,2,d];nn=n[:,:,:,s,1,d]-n[:,:,:,s,2,d]
                for j,mode in enumerate(allm):rows.append(dict(panel=panel,cohort=cohort,regions=";".join(which),metric=metric,scenario=sc[s],condition="B_minus_Beq",domain=domains[d],mode=mode,**fidelity(oo,nn[j])))
D=pd.DataFrame(rows);D.to_csv(OUT/"pattern_retention.csv",index=False)
support=[];diagnostics=[]
for r in ["ALL"]+regions:
    take=np.ones(len(pr),bool) if r=="ALL" else pr==r
    sub=cp.loc[take]
    support.append(dict(region=r,n=len(sub),active_P=int((sub.P>0).sum()),active_T=int((sub["T"]>0).sum()),active_PT=int((sub.PT>0).sum()),diet=int(good[take].all(1).sum()),mean_n=float(sub.n.mean()),mean_k=float(sub.PT.mean())))
    for j,mode in enumerate(modes):
        vv=mov[j][:,take]
        for s in p3:
            t=tv[j][:,take,s];z=dist[j][:,take]
            diagnostics.append(dict(region=r,mode=mode,scenario=sc[s],mean_moved=float(vv.mean()),mean_q_tv=float(t.mean()),mean_tv_per_moved=float(t.sum()/vv.sum()) if vv.sum()>0 else None,mean_phylo_distance=float(z[:,:,0].mean()),mean_trait_distance=float(z[:,:,1].mean())))
pd.DataFrame(diagnostics).to_csv(OUT/"displacement.csv",index=False)
# Pairwise comparisons on identical dose and cohort. Compare the mean-null vectors' fidelity and amplitude.
pairs=[("P","U"),("T","U"),("PT","U"),("Pmax","U_P"),("Tmax","U_T")]
comparisons=[]
for key,g in D.groupby(["cohort","metric","scenario","condition","domain"]):
    w=g.set_index("mode")
    for p,u in pairs:
        a0,b0=w.loc[p],w.loc[u]
        comparisons.append(dict(zip(["cohort","metric","scenario","condition","domain"],key))|dict(mode=p,control=u,pattern_gain=float(a0.pattern_retention-b0.pattern_retention) if pd.notna(a0.pattern_retention) and pd.notna(b0.pattern_retention) else None,amp_ratio=float(a0.amplitude_retention/b0.amplitude_retention) if pd.notna(a0.amplitude_retention) and pd.notna(b0.amplitude_retention) and b0.amplitude_retention>1e-12 else None))
E=pd.DataFrame(comparisons);E.to_csv(OUT/"matched_comparisons.csv",index=False)
def clean(d):return json.loads(d.to_json(orient="records"))
summary=[]
for key,g in E.groupby(["cohort","metric","condition","domain","mode","control"]):
    z=g.pattern_gain.dropna();a0=g.amp_ratio.dropna()
    summary.append(dict(zip(["cohort","metric","condition","domain","mode","control"],key))|dict(n=len(z),wins=int((z>0).sum()),min=float(z.min()) if len(z) else None,max=float(z.max()) if len(z) else None,amp_min=float(a0.min()) if len(a0) else None,amp_max=float(a0.max()) if len(a0) else None))
primary=D.query("cohort=='all' and scenario=='P3_reference' and metric=='delta_pp' and condition in ['B22','B_eq22'] and domain in ['F','A','I3','A_minus_F']")
result=dict(status="COMPLETE_MATCHED_PROFILE_SWAPS",panel=panel,cells=len(f),replay_checks=checks,max_replay_error=err,swap_evaluations=checks_swap,support=support,displacement=diagnostics,reference=clean(primary[["condition","domain","mode","pattern_retention","amplitude_retention","correlation"]]),comparison_summary=summary,rows=len(D),limits="Conditional intact-roster pair-transposition nulls; equal mobility not equal profile displacement. Wing-trained q; not independent biological validation.")
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
short={k:v for k,v in result.items() if k not in ["displacement","comparison_summary"]}
short["displacement"]=[r for r in diagnostics if r["region"]=="ALL" and r["scenario"]=="P3_reference"]
short["comparison_summary"]=[r for r in summary if r["cohort"] in ["all","active_PT"] and r["condition"] in ["B22","B_eq22"] and r["domain"] in ["F","A","I3","A_minus_F"]]
print("FD29_RESULT "+json.dumps(short,allow_nan=False),flush=True)
