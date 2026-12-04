"""Restore only FD29 reporting from the completed, hash-pinned swap checkpoints."""
import pathlib,sys
fd29path=pathlib.Path(__file__).resolve().with_name("run_fd29.py")
fd29text=fd29path.read_text()
# Run the existing, corrected initialization; no swap generation.
exec(compile(fd29text.split("rng=np.random.default_rng(20261229+1000*panel)")[0],str(fd29path),"exec"),globals())
OUT=pathlib.Path("fd29_recovery_out");OUT.mkdir(exist_ok=True)
checkpoint=f"fd29-checkpoint-{panel}.zip"
PINS[checkpoint]={1:"951a0b4a67916cf2139cfdcbfd8ea3b242b7c3829e55f924eb2d0601dea553f6",2:"6acfcbd123b6a3959c2d85d71792db870674380f4e4f46c32ddc156ec8046f42"}[panel]
with pin(checkpoint) as z:
    sw=arr(member(z,"swaps.npz"))
    cp=pd.read_csv(io.BytesIO(member(z,"capacity.csv")))
    prior=pd.read_csv(io.BytesIO(member(z,"pattern_retention.csv")))
N=49;modes=["U","P","T","PT","U_P","Pmax","U_T","Tmax"]
for k,vals in [("cell",f.cell.to_numpy()[picked]),("region",pr),("scenarios",sc),("conditions",conds),("domains",domains),("modes",modes)]:
    req(np.array_equal(sw[k],vals),"checkpoint axis "+k)
req(np.array_equal(cp.cell,sw["cell"]) and np.array_equal(cp.region,pr),"capacity keys")
req(len(cp)==144,"panel size")
for i,k0 in enumerate(picked):
    ids=np.flatnonzero(roster[k0]);row=cp.iloc[i]
    req(row["n"]==len(ids),"roster size")
    for nm,lab in [("P",phy),("T",trait),("PT",joint)]:
        expected=int((np.unique(lab[ids],return_counts=True)[1]//2).sum())
        req(row[nm]==expected,"capacity "+nm)
X=sw["fraction"];mov=sw["moved"];tv=sw["q_tv"];dist=sw["distances"]
req(X.shape==(8,49,144,8,5,4),"checkpoint fraction shape")
req(mov.shape==(8,49,144) and tv.shape==(8,49,144,8) and dist.shape==(8,49,144,2),"checkpoint diagnostic shape")
req(np.all(np.isfinite(mov)) and np.all(np.isfinite(tv)) and np.all(np.isfinite(dist)),"finite checkpoint")
req(np.all((tv>=0)&(tv<=1+1e-12)) and np.all(dist>=0),"diagnostic bounds")
for j,mode in enumerate(modes):
    dose=cp["P"] if mode in ["U_P","Pmax"] else cp["T"] if mode in ["U_T","Tmax"] else cp["PT"]
    expected=np.broadcast_to(2*dose.to_numpy()/cp["n"].to_numpy(),(N,144))
    close(mov[j],expected)
    inactive=np.flatnonzero(dose.to_numpy()==0)
    if len(inactive):close(X[j][:,inactive],np.broadcast_to(Y[inactive],(N,len(inactive),8,5,4)))
    p0= X[j,:,:,sc.index("P0_reference")]
    req(np.nanmax(np.abs(p0))<1e-9,"P0 fraction")
req(np.array_equal(mov[0],mov[1]) and np.array_equal(mov[0],mov[2]) and np.array_equal(mov[0],mov[3]),"common matched doses")
req(np.array_equal(mov[4],mov[5]) and np.array_equal(mov[6],mov[7]),"max matched doses")
checks_swap=int(np.prod(mov.shape))
# Recreate exact reporting from the original arrays, then compare the saved table.
report=fd29text.split("# Include original unrestricted full Q solely as reference for the same cells.")[1]
split='D=pd.DataFrame(rows);D.to_csv(OUT/"pattern_retention.csv",index=False)'
before,after=report.split(split,1)
exec(compile(before+"\nD=pd.DataFrame(rows)\n",str(fd29path),"exec"),globals())
key=["panel","cohort","regions","metric","scenario","condition","domain","mode","status"]
pd.testing.assert_frame_equal(prior[key],D[key],check_dtype=False)
numeric=["amplitude_retention","pattern_retention","correlation","observed_span","expected_span"]
for k in numeric:close(prior[k].to_numpy(float),D[k].to_numpy(float))
for k in ["draw_amp_range","draw_pattern_range","observed","expected"]:
    for a0,b0 in zip(prior[k],D[k]):
        if not isinstance(b0,list):
            req(pd.isna(a0) and pd.isna(b0),"missing list")
        else:close(np.asarray(ast.literal_eval(a0)),np.asarray(b0))
D.to_csv(OUT/"pattern_retention.csv",index=False)
cp.to_csv(OUT/"capacity.csv",index=False)
print("FD29 checkpoint replay passed",panel,len(D),checks_swap,flush=True)
exec(compile(after,str(fd29path),"exec"),globals())
