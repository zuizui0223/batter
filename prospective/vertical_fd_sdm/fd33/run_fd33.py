"""FD33: shared-roster cross-forest contrasts, null-normalized assignment."""
import pathlib,sys
p31=pathlib.Path(__file__).resolve().parents[1]/"fd31"/"run_fd31b.py"
s31=p31.read_text()
prefix=s31.split("rng=np.random.default_rng(20261230)")[0]
assert "known source overlap" in prefix and "rows=[];support=[];paired=[]" not in prefix
exec(compile(prefix,str(p31),"exec"),globals())
from scipy.stats import spearmanr
from itertools import combinations,permutations
O=pathlib.Path("fd33_out");O.mkdir(exist_ok=True)
PINS["fd31b.zip"]="e9669f2e6ba3d2297d411a9f6f55c650788350eeb584b14bf0364c5e3c8be8bd"
PINS["fd32.zip"]="be8a9341864dd6a620785fd695408a8e2b4a97577dd59d165bccd9d99abe512a"
with pin("fd31b.zip") as z:
    old=pd.read_csv(io.BytesIO(member(z,"panel_scores.csv")))
with pin("fd32.zip") as z:
    geo=pd.read_csv(io.BytesIO(member(z,"forest_geometry.csv")))
req(len(old)==630,"FD31 original size")
g=geo[(geo.source=="B4_capture")&(geo.status=="ADMITTED")].copy()
forests=sorted(set(g[g.grain=="coarse"].forest)&set(g[g.grain=="native"].forest))
req(forests==["Amana","Madre_Selva","Paracou","Pinkaiti","RioDoce","Rio_Itaya","SaltoMorato"],"FD32B exact forest support")
g=g[g.forest.isin(forests)].set_index(["forest","grain"],verify_integrity=True)
req(len(g)==14 and g.region.eq("South_America").all(),"geometry support")
# Validate numerical identity of original FD31 B4 response before any shared-roster scoring.
def frac(D,q):
    q=np.asarray(q,float);n=len(q);w=float(q.mean());v=float(q.var());gg=float(D.mean())
    if gg<=1e-14:return np.nan,np.nan,np.nan
    if w<=0 or w>=1:return 0.,0.,np.nan
    E=v/((n-1)*w*(1-w))
    x=q-w;den=n*n*gg*w*(1-w)
    B=float(-x@D@x/den)
    h=q/n;l=(1-q)/n
    direct=(gg-h@D@h/w-l@D@l/(1-w))/gg
    close(np.array(B),np.array(direct))
    req(-1e-9<=B<=1+1e-9,"Rao")
    L=align(D,q)
    if E>1e-14:close(np.array(B),np.array(E*L))
    return B,E,L
def align(D,z):
    z=np.asarray(z,float);x=z-z.mean();v=float(np.mean(x*x));gg=float(D.mean());n=len(z)
    if gg<=1e-14 or v<=1e-14:return np.nan
    return float(-(n-1)*(x@D@x)/(n*n*gg*v))
# exact null mean, representative roster shape checks
rng=np.random.default_rng(20261231)
for n in range(3,8):
    D=cdist(np.arange(n)[:,None],np.arange(n)[:,None])
    z=rng.normal(size=n);a0=align(D,z)
    close(np.array(a0),np.array(align(D,z+8.75)))
    X=np.array(list(permutations(z)));X-=X.mean(1,keepdims=True)
    v=(X*X).mean(1)
    vv=-(n-1)*np.einsum("bi,ij,bj->b",X,D,X)/(n*n*D.mean()*v)
    close(np.array(vv.mean()),np.array(1.))
source=sources["B4_capture"]
panels_by={}
replay=0
for cohort,(ns,DD) in cohorts.items():
    ix={s:i for i,s in enumerate(ns)}
    for cut,mn in [(5,3),(10,3),(5,4)]:
        panels={}
        for (f0,c0),a0 in source.groupby(["forest","condition"],sort=True):
            if f0 in EX:continue
            z=a0[a0.species.isin(ns)&(a0.total>=cut)].sort_values("species").set_index("species",verify_integrity=True)
            if len(z)<mn or min(z.low.sum(),z.high.sum())<=0:continue
            # Replay even if not in the matched seven.
            ids=[ix[s] for s in z.index]
            for sm in [0.,.5]:
                q0=(z.high.to_numpy()+sm)/(z.total.to_numpy()+2*sm)
                for dom,d0 in DD.items():
                    D=d0[np.ix_(ids,ids)];B,E,L=frac(D,q0)
                    o=old[(old.cohort==cohort)&(old.source=="B4_capture")&(old.cut==cut)&(old.min_species==mn)&(old.forest==f0)&(old.condition==c0)&(old.smoothing==sm)&(old.domain==dom)]
                    req(len(o)==1,"replay key")
                    close(np.array([B,E]),np.array([o.observed.iloc[0],o.null_expected.iloc[0]]));replay+=2
            if f0 in forests:panels[(f0,c0)]=z
        panels_by[(cohort,cut,mn)]=panels
print("FD33 original panel replay",replay,"max",err,flush=True)
def evaluate(z,ns,DD,kind):
    ix={s:i for i,s in enumerate(ns)}
    ids=[ix[s] for s in z.index]
    if kind=="logit":
        v=np.log((z.high.to_numpy()+.5)/(z.low.to_numpy()+.5))
        out={"E":np.nan}
        for d,D0 in DD.items():
            D=D0[np.ix_(ids,ids)];out["L_"+d]=align(D,v);close(np.array(out["L_"+d]),np.array(align(D,v+3.25)))
    else:
        sm=0 if kind=="raw" else .5
        v=(z.high.to_numpy()+sm)/(z.total.to_numpy()+2*sm)
        out={};ex=[]
        for d,D0 in DD.items():
            D=D0[np.ix_(ids,ids)]
            B,E,L=frac(D,v);out["B_"+d]=B;out["L_"+d]=L
            if np.isfinite(E):ex.append(E)
        req(len(ex)>=2,"F/A null defined")
        close(np.array(ex),np.repeat(ex[0],len(ex)))
        out["E"]=ex[0]
        out["C"]=100*(out["B_A"]-out["B_F"])
    out["LA_minus_LF"]=out["L_A"]-out["L_F"]
    if kind!="logit" and np.isfinite(out["LA_minus_LF"]):close(np.array(out["C"]),np.array(100*out["E"]*out["LA_minus_LF"]))
    return out
rows=[];panel_support=[];triplet=[]
for (cohort,cut,mn),panels in panels_by.items():
    ns,DD=cohorts[cohort]
    info=dict(cohort=cohort,cut=cut,min_species=mn)
    for (fa,fb) in combinations(forests,2):
        for (f0,c0),a0 in panels.items():
            if f0!=fa:continue
            for (f1,c1),b0 in panels.items():
                if f1!=fb:continue
                ss=sorted(set(a0.index)&set(b0.index));n=len(ss)
                good=n>=mn
                aa=a0.loc[ss];bb=b0.loc[ss]
                good=good and min(aa.low.sum(),aa.high.sum(),bb.low.sum(),bb.high.sum())>0
                panel_support.append(info|dict(forest1=fa,forest2=fb,condition1=c0,condition2=c1,n=n,matched_species=";".join(ss),admitted=bool(good)))
                if not good:continue
                req(aa.index.equals(bb.index),"shared roster")
                for kind in ["raw","smooth","logit"]:
                    u=evaluate(aa,ns,DD,kind);v=evaluate(bb,ns,DD,kind)
                    r0=info|dict(forest1=fa,forest2=fb,condition1=c0,condition2=c1,kind=kind,n=n,matched_species=";".join(ss))
                    for k in u:
                        r0["first_"+k]=u[k];r0["second_"+k]=v[k];r0["d_"+k]=v[k]-u[k]
                    if kind!="logit" and np.isfinite(u["LA_minus_LF"]) and np.isfinite(v["LA_minus_LF"]):
                        r0["d_assignment_pp"]=100*(u["E"]+v["E"])/2*(v["LA_minus_LF"]-u["LA_minus_LF"])
                        r0["d_spread_pp"]=100*(u["LA_minus_LF"]+v["LA_minus_LF"])/2*(v["E"]-u["E"])
                        close(np.array(r0["d_C"]),np.array(r0["d_assignment_pp"]+r0["d_spread_pp"]))
                    rows.append(r0)
    if cut==5 and mn==3:
        ts={}
        for (f0,c0),z in panels.items():
            for ss in combinations(z.index,3):
                z0=z.loc[list(ss)]
                if min(z0.low.sum(),z0.high.sum())<=0:continue
                ts.setdefault(ss,[]).append((f0,c0,z0))
        for ss,lst in sorted(ts.items()):
            if len(set(x[0] for x in lst))<3:continue
            for kind in ["raw","smooth","logit"]:
                tt=[]
                for f0,c0,z in lst:
                    y=evaluate(z,ns,DD,kind)["LA_minus_LF"]
                    if np.isfinite(y):tt.append((f0,y))
                if len(set(x[0] for x in tt))<3:continue
                df=pd.DataFrame(tt,columns=["forest","y"]).groupby("forest",as_index=False).y.mean()
                for grain in ["coarse","native"]:
                    x=np.array([g.loc[(f0,grain),"relative_center"] for f0 in df.forest])
                    y=df.y.to_numpy()
                    rho=float(spearmanr(x,y).statistic) if np.ptp(x)>1e-12 and np.ptp(y)>1e-12 else None
                    triplet.append(info|dict(kind=kind,grain=grain,taxa=";".join(ss),n_forests=len(df),forests=";".join(df.forest),rho=rho))
R=pd.DataFrame(rows);PS=pd.DataFrame(panel_support);TR=pd.DataFrame(triplet)
R.to_csv(O/"condition_pair_scores.csv",index=False);PS.to_csv(O/"condition_pair_support.csv",index=False);TR.to_csv(O/"triplets.csv",index=False)
# Graph aggregation: one row per forest pair, averaged only over defined common-condition-pair effects.
# Same support for both grains, and same q-cohort for d_C vs decomposition.
targetnames=["d_LA_minus_LF","d_L_A","d_L_F","d_C","d_assignment_pp","d_spread_pp"]
def maximum_matchings(edges):
    # Enumerate all disjoint edge sets, retain maximal cardinality.
    ans=[()]
    for j,(a,b) in enumerate(edges):
        for m in list(ans):
            used={x for k in m for x in edges[k]}
            if a not in used and b not in used:ans.append(m+(j,))
    m=max(map(len,ans))
    return [q for q in ans if len(q)==m]
def stats(x,y):
    use=np.isfinite(x)&np.isfinite(y)&(np.abs(x)>1e-12)
    x=x[use];y=y[use]
    if not len(x):return None,None,0
    s=float(x@y/(x@x))
    c=float(np.mean(np.where(np.abs(y)<=1e-12,.5,(np.sign(x)==np.sign(y)).astype(float))))
    return s,c,len(x)
edgesout=[];summary=[]
if len(R):
    for key,z in R.groupby(["cohort","cut","min_species","kind"],sort=True):
        info=dict(zip(["cohort","cut","min_species","kind"],key))
        for target in targetnames:
            if target not in z or not np.isfinite(z[target]).any():continue
            a0=z[np.isfinite(z[target])].groupby(["forest1","forest2"],as_index=False).agg(value=(target,"mean"),condition_pairs=(target,"size"),n_shared=("n","mean"))
            # Same finite edge support in both grains. Environmental differences retain exact orientation.
            edges=list(zip(a0.forest1,a0.forest2));incident=sorted({a for e0 in edges for a in e0})
            mm=maximum_matchings(edges);maxsize=len(mm[0])
            for grain in ["coarse","native"]:
                for predictor in ["relative_center","H","density"]:
                    x=np.array([float(g.loc[(b,grain),predictor]-g.loc[(a,grain),predictor]) for a,b in edges])
                    y=a0.value.to_numpy()
                    sl,co,n0=stats(x,y)
                    loo=[]
                    for f0 in incident:
                        keep=np.array([f0 not in e0 for e0 in edges])
                        ss,cc,nn=stats(x[keep],y[keep]);nv=len({a for e0,k in zip(edges,keep) if k for a in e0})
                        if ss is not None:loo.append((ss,cc,nv))
                    ms=[]
                    for idx in mm:
                        i=np.array(idx,int);ss,cc,nn=stats(x[i],y[i])
                        if ss is not None:ms.append((ss,cc,nn))
                    status="DESCRIPTIVE" if len(incident)>=6 and n0>=6 and maxsize>=3 and len(loo)==len(incident) and all(t[2]>=4 for t in loo) else "SUPPORT_STOP"
                    summary.append(info|dict(target=target,grain=grain,predictor=predictor,forests=len(incident),edges=len(edges),nonzero_edges=n0,condition_pairs=int(a0.condition_pairs.sum()),max_disjoint_edges=maxsize,max_matchings=len(mm),status=status,slope=sl,concordance=co,loo_slope_min=min(t[0] for t in loo) if loo else None,loo_slope_max=max(t[0] for t in loo) if loo else None,loo_concordance_min=min(t[1] for t in loo) if loo else None,matching_slope_min=min(t[0] for t in ms) if ms else None,matching_slope_max=max(t[0] for t in ms) if ms else None,matching_concordance_min=min(t[1] for t in ms) if ms else None,matching_defined=len(ms)))
                    for row,xx in zip(a0.itertuples(),x):edgesout.append(info|dict(target=target,grain=grain,predictor=predictor,forest1=row.forest1,forest2=row.forest2,condition_pairs=int(row.condition_pairs),n_shared=float(row.n_shared),dx=float(xx),dy=float(row.value)))
S=pd.DataFrame(summary);S.to_csv(O/"graph_summary.csv",index=False);pd.DataFrame(edgesout).to_csv(O/"edge_scores.csv",index=False)
def clean(a):return json.loads(a.to_json(orient="records"))
primary=S.query("cohort=='FAT146' and cut==5 and min_species==3 and predictor=='relative_center'") if len(S) else S
z=primary[primary.target=="d_LA_minus_LF"] if len(primary) else primary
gate=bool(len(z)==6 and z.status.eq("DESCRIPTIVE").all() and (z.slope>0).all() and (z.concordance>.5).all() and (z.loo_slope_min>0).all() and (z.matching_slope_min>0).all() and (z.matching_defined==z.max_matchings).all())
support=[]
for key,p0 in PS.groupby(["cohort","cut","min_species"]):
    pp=p0[p0.admitted]
    ee=pp[["forest1","forest2"]].drop_duplicates()
    support.append(dict(zip(["cohort","cut","min_species"],[str(key[0]),int(key[1]),int(key[2])]))|dict(candidate_condition_pairs=len(p0),eligible_condition_pairs=len(pp),edges=len(ee),forests=len(set(ee.forest1)|set(ee.forest2)),roster_min=int(pp.n.min()) if len(pp) else None,roster_max=int(pp.n.max()) if len(pp) else None))
trip_s=[]
if len(TR):
    for key,z0 in TR.groupby(["cohort","kind","grain"]):
        x=z0.rho.dropna()
        trip_s.append(dict(zip(["cohort","kind","grain"],key))|dict(triplets=len(z0),defined=len(x),positive=int((x>0).sum()),min_rho=float(x.min()) if len(x) else None,max_rho=float(x.max()) if len(x) else None,mean_rho=float(x.mean()) if len(x) else None,max_forests=int(z0.n_forests.max())))
receipt=dict(status="COMPLETE_SHARED_ROSTER_DIAGNOSTIC",source_hashes=PINS,forests=forests,replay_values=replay,checks=checks,max_numeric_error=err,condition_rows=len(R),graph_rows=len(S),gate=gate,support=support,primary=clean(primary),alignment_sensitivity=clean(S.query("target=='d_LA_minus_LF' and predictor=='relative_center'")),triplet_summary=trip_s,limits="Retrospective shared-roster pair contrasts; overlapping edges, no independent study, local vegetation or species-specific detection calibration. Conditional equal-species observed record alignment, not actual ecological FD response.")
(O/"result.json").write_text(json.dumps(receipt,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n");print("FD33_RESULT "+json.dumps(receipt,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)),flush=True)
