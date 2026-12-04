"""FD27: exact atlas replay and balanced cross of intact rosters / height geometry."""
import pathlib, sys
# Use the exact already executed FD26 initialization, ending before its cell loop.
src=pathlib.Path(__file__).resolve().parents[1]/"fd26"/"run_fd26.py"
prefix=src.read_text().split("rows=[];G=[];ret=[];direct=0;err=0.")[0]
assert prefix.endswith('exec(compile(ast.Module(body=nodes,type_ignores=[]),"fd24_kernel","exec"),globals())\n')
exec(compile(prefix,str(src),"exec"),globals())
OUT=pathlib.Path("fd27_out");OUT.mkdir(exist_ok=True)
PINS["fd26-reconstructed-metrics.zip"]="bd8ba7dd1cd32ba47b37f8157c83d19d0b20f5152e4fd685b34bd8f2e33109a6"
with pin("fd26-reconstructed-metrics.zip") as z:
    f=pd.read_csv(io.BytesIO(member(z,"reconstructed_cells.csv")))
    archived=arr(member(z,"reconstructed_primary_metrics.npz"))
req(len(f)==1925 and f.cell.is_unique and f.paired_native.sum()==53793,"archive support")
req(np.array_equal(archived["cell"],f.cell) and np.array_equal(archived["species"],cn),"archive keys")
for key,expected in [("scenarios",sc),("conditions",conds),("coordinate",["relative","absolute"]),("domains",domains),("metrics",metrics)]:
    req(list(archived[key])==expected,"archive axis "+key)
G0=archived["G"];req(G0.shape==(1925,8,5,2,4,4),"archive shape")
fidx=cmeta.reset_index(names="cindex").set_index("cell",verify_integrity=True)
req(set(f.cell)<=set(fidx.index),"source cell keys")
eligible=[]
for row in cmeta.itertuples():
    gg=groups.get(int(row.cell),np.array([],int))
    if len(gg)>=5 and len(gg)/row.native_cells>=.5:eligible.append(row.cell)
req(np.array_equal(eligible,f.cell),"exact admitted keys")
rosters=[];geom=[];fixed=[];maxerr=0.;replay_checks=0
common_mat=matrices(np.array([25.]),np.array([18.75]),False)
std=np.empty((len(f),3,len(sc),5,4,4))
for i,row in enumerate(f.itertuples()):
    z=fidx.loc[row.cell];g=groups[int(row.cell)]
    ids=np.flatnonzero(C[int(z.cindex)]);u=q[:,ids];d=DD[:,ids][:,:,ids]
    req(len(g)==row.paired_native and len(ids)==row.n_common and z.native_cells==row.native_cells and z.region==row.region,"local support")
    h0=v["mean_2020"][g];h1=v["mean_2022"][g]
    close(np.array([h0.mean(),h1.mean()]),np.array([row.H20,row.H22]),1e-9)
    mats=[]
    for co,rel in enumerate([True,False]):
        mat=matrices(h0,h1,rel);o,rr,J=calc_cell(u,d,mat)
        prev=G0[i,:,:,co]
        close(o,prev);close(rr,archived["retained_mass"][i])
        finite=np.isfinite(prev);maxerr=max(maxerr,float(np.max(abs(o[finite]-prev[finite]))));replay_checks+=o.size+rr.size
        mats.append(mat)
    rosters.append((u,d));geom.append(mats[1]);fixed.append(matrices(h0,h0*.75,False))
    std[i,0]=G0[i,:,:,1];std[i,1]=calc_cell(u,d,fixed[-1])[0];std[i,2]=calc_cell(u,d,common_mat)[0]
req(np.max(std[:,:,sc.index("P0_reference"),:,:,2])<1e-10,"P0 std")
print("FD27 archive replay passed",replay_checks,maxerr,flush=True)
regions=sorted(f.region.unique());req(len(regions)==6,"regions")
ridx={r:np.flatnonzero(f.region.eq(r).to_numpy()) for r in regions}
p3=[i for i,s in enumerate(sc) if s.startswith("P3_")]
geonames=["annual_actual","local_25pct","common_25_to_18_75"]
# Axis of G: roster, scenario, condition, domain, metric.
def cohorts(G):
    # Scope all six P3 scenarios + all conditions in the particular geometry.
    # Diet gamma is zero exactly for some rosters and is excluded, never zero filled.
    good=np.isfinite(G[:,p3,:,:,3]).all(axis=(1,2))
    return [("F_A_I3",[0,1,3],good[:,[0,1,3]].all(axis=1)),("all_domains",[0,1,2,3],good.all(axis=1))]
def summarize(x,y):
    if not len(x):return dict(baseline=None,after=None,delta_pp=None,relative_percent=None)
    a=float(np.mean(x));b=float(np.mean(y))
    return dict(baseline=a,after=b,delta_pp=100*(b-a),relative_percent=100*(b-a)/a if a>1e-12 else None)
summary=[]
# Same roster support across all three geometries.
std_good=np.isfinite(np.take(std[...,3],p3,axis=2)).all(axis=(1,2,3))
for cohort,ds in [("F_A_I3",[0,1,3]),("all_domains",[0,1,2,3])]:
    valid=std_good[:,ds].all(1)
    for reg in ["ALL"]+regions:
        ii=np.flatnonzero(valid&(np.ones(len(f),bool) if reg=="ALL" else f.region.eq(reg).to_numpy()))
        for g,gn in enumerate(geonames):
            for s in p3:
                for j,k in enumerate(conds[1:],1):
                    for d in ds:
                        a=std[ii,g,s,0,d,3];b=std[ii,g,s,j,d,3]
                        summary.append(dict(cohort=cohort,region=reg,geometry=gn,scenario=sc[s],condition=k,domain=domains[d],n=len(ii),**summarize(a,b)))
S=pd.DataFrame(summary);S.to_csv(OUT/"standardized_atlas.csv",index=False)
np.savez_compressed(OUT/"standardized_metrics.npz",cell=f.cell.to_numpy(),geometries=np.array(geonames),scenarios=np.array(sc),conditions=np.array(conds),domains=np.array(domains),metrics=np.array(metrics),G=std)
def decompose(z):
    z=np.asarray(z,float);req(np.isfinite(z),"finite factorial")
    mu=z.mean();a=z.mean(1)-mu;b=z.mean(0)-mu;ix=z-mu-a[:,None]-b[None,:]
    ss=np.array([z.shape[1]*(a*a).sum(),z.shape[0]*(b*b).sum(),(ix*ix).sum()])
    total=((z-mu)**2).sum()
    req(abs(ss.sum()-total)<1e-9*max(1,total),"factorial closure")
    return dict(composition=float(ss[0]/total) if total>1e-16 else None,geometry=float(ss[1]/total) if total>1e-16 else None,interaction=float(ss[2]/total) if total>1e-16 else None,total_ss=float(total),grand_mean=float(mu),row_span=float(np.ptp(z.mean(1))),column_span=float(np.ptp(z.mean(0))),largest=["composition","geometry","interaction"][int(np.argmax(ss))] if total>1e-16 else None)
# Algebra check separate from ecological model.
test=decompose(np.array([[1.,2.,3.],[4.,5.,6.]]));req(abs(test["composition"]+test["geometry"]-1)<1e-12 and test["interaction"]<1e-12,"factorial selftest")
crossrows=[];decomps=[];pairing=[];samples=[];crosschecks=0
for panel,seed in enumerate([20261227,20261228],1):
    rng=np.random.default_rng(seed)
    picked=np.concatenate([np.sort(rng.choice(ridx[r],24,replace=False)) for r in regions])
    req(len(set(picked))==144,"panel unique")
    panelreg=np.repeat(regions,24)
    req(np.array_equal(f.region.to_numpy()[picked],panelreg),"panel regions")
    for p,i in enumerate(picked):samples.append(dict(panel=panel,seed=seed,position=p,cell=int(f.cell.iloc[i]),region=panelreg[p],n_species=int(f.n_common.iloc[i])))
    # Only fraction retained in cross archive; all other metrics are checked in atlas replay.
    X=np.empty((144,144,len(sc),5,4),float)
    for a,i in enumerate(picked):
        u,d=rosters[i]
        for b,j in enumerate(picked):
            w=calc_cell(u,d,geom[j])[0]
            req(np.max(w[sc.index("P0_reference"),:,:,2])<1e-10,"cross P0")
            X[a,b]=w[:,:,:,3]
            if a==b:close(w,G0[i,:,:,1]);crosschecks+=w.size
    np.savez_compressed(OUT/f"cross_panel{panel}.npz",cell=f.cell.to_numpy()[picked],regions=panelreg,scenarios=np.array(sc),conditions=np.array(conds),domains=np.array(domains),fraction=X)
    print("FD27 crossed panel",panel,"pairs",144*144,flush=True)
    # Common complete roster support for all donor geometries, P3 and conditions.
    good=np.isfinite(np.take(X,p3,axis=2)).all(axis=(1,2,3))
    for cohort,ds in [("F_A_I3",[0,1,3]),("all_domains",[0,1,2,3])]:
        valid=good[:,ds].all(1)
        donorregs=[r for r in regions if int((valid&(panelreg==r)).sum())>=8]
        req(len(donorregs)>0,"no valid donors")
        if cohort=="F_A_I3":req(len(donorregs)==6 and valid.all(),"primary cross support")
        for s in p3:
            for k,condition in enumerate(conds[1:],1):
                mats={metric:{d:np.zeros((len(donorregs),6)) for d in ds} for metric in ["delta_pp","relative_percent"]}
                for a,r in enumerate(donorregs):
                    ar=np.flatnonzero(valid&(panelreg==r))
                    for b,t in enumerate(regions):
                        br=np.flatnonzero(panelreg==t)
                        for d in ds:
                            aa=X[np.ix_(ar,br,[s],[0],[d])].ravel();bb=X[np.ix_(ar,br,[s],[k],[d])].ravel()
                            w=summarize(aa,bb);req(w["relative_percent"] is not None,"undefined cross mean")
                            for metric in mats:mats[metric][d][a,b]=w[metric]
                            crossrows.append(dict(panel=panel,cohort=cohort,scenario=sc[s],condition=condition,roster_region=r,geometry_region=t,domain=domains[d],rosters=len(ar),geometries=len(br),**w))
                            if r==t:
                                aa=X[ar,ar,s,0,d];bb=X[ar,ar,s,k,d]
                                vlocal=summarize(aa,bb)
                                pairing.append(dict(panel=panel,cohort=cohort,scenario=sc[s],condition=condition,region=r,domain=domains[d],n=len(ar),local_delta_pp=vlocal["delta_pp"],crossed_delta_pp=w["delta_pp"],local_minus_crossed=vlocal["delta_pp"]-w["delta_pp"]))
                for metric,dm in mats.items():
                    for name,mat in [(domains[d],dm[d]) for d in ds]+[("A_minus_F",dm[1]-dm[0])]:
                        decomps.append(dict(panel=panel,cohort=cohort,scenario=sc[s],condition=condition,metric=metric,domain=name,roster_regions=";".join(donorregs),**decompose(mat)))
Xtab=pd.DataFrame(crossrows);V=pd.DataFrame(decomps);P=pd.DataFrame(pairing)
Xtab.to_csv(OUT/"regional_cross.csv",index=False);V.to_csv(OUT/"factorial_decomposition.csv",index=False);P.to_csv(OUT/"pairing_diagnostic.csv",index=False);pd.DataFrame(samples).to_csv(OUT/"sampled_cells.csv",index=False)
def clean(d):return json.loads(d.to_json(orient="records"))
primary=V.query("cohort=='F_A_I3' and metric=='delta_pp' and scenario=='P3_reference'")
rel=V.query("cohort=='F_A_I3' and metric=='relative_percent' and scenario=='P3_reference'")
sens=[]
for keys0,g in V.query("cohort=='F_A_I3'").groupby(["metric","condition","domain"]):
    sens.append(dict(zip(["metric","condition","domain"],keys0))|dict(n=len(g),largest_counts=g.largest.value_counts().to_dict(),component_ranges={k:[float(g[k].min()),float(g[k].max())] for k in ["composition","geometry","interaction"]}))
stdref=S.query("scenario=='P3_reference' and cohort=='F_A_I3' and condition in ['B22','B_eq22']")
# concise summary of domain responses across geometries
std_global=S.query("scenario=='P3_reference' and region=='ALL' and condition in ['B22','B_eq22']")
result=dict(status="COMPLETE_CONDITIONAL_CROSSED_SCENARIOS",cells=len(f),native=int(f.paired_native.sum()),species=len(cn),replay_checks=replay_checks,max_replay_error=maxerr,cross_diagonal_checks=crosschecks,cross_pairs=2*144*144,standardized_rows=len(S),cross_rows=len(Xtab),factorial_rows=len(V),reference_delta=clean(primary),reference_relative=clean(rel),sensitivity=sens,standardized_reference=clean(stdref),global_reference=clean(std_global),limits="Descriptive decomposition of modeled regional means, not actual bat FD or causal components. Balanced panels of existing cells; no independent replicates or range transfer assertion.")
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("FD27_RESULT "+json.dumps(result,allow_nan=False),flush=True)
