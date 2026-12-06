"""B59T: recorded vertical allocation weighting, not true use/height.
Archived capture cohort and independent Italian acoustic endpoint stay separate.
"""
import sys,io,hashlib,json,zipfile,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def emit(k,x):print(k,dump(x),flush=True)
audit={}
def close(k,a,b,tol=1e-10):
    a,b=np.asarray(a,float),np.asarray(b,float);req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),k+" shape")
    ok=np.isfinite(a);req(np.array_equal(ok,np.isfinite(b)),k+" finite")
    e=float(np.max(abs(a[ok]-b[ok]),initial=0));req(e<tol,k+" "+str(e));audit[k]=max(e,audit.get(k,0.))
# Original source parser only, no earlier score/model rerun.
p=Path(__file__).with_name("stage_b49_joint_capture_feasibility.py");b=p.read_bytes();req(blob(b)=="a00cf586b464e479b64a5ddd8d4541c83c2f66bf","B49 loader")
s,sep,_=b.decode().partition("\nhistorical=");req(sep,"source boundary")
env={"__name__":"b59t_loader"};exec(compile(s,str(p),"exec"),env)
D=pd.DataFrame(env["raw"]);req(len(D)==418 and D.species.nunique()==146 and D.panel.nunique()==17 and D.landscape.nunique()==16 and D.n.sum()==10627 and D.low.sum()==5333 and D.high.sum()==5294,"original B49 roster")
req(not D.duplicated(["panel","species"]).any() and (D.n==D.low+D.high).all(),"unique source rows")
country={"Amana":"Brazil","BDFFP":"Brazil","Catuaba":"Brazil","Pinkaiti":"Brazil","RioDoce":"Brazil","SaltoMorato":"Brazil","Paranapiacaba":"Brazil",
         "Caparu":"Colombia","Guacharacal":"Colombia","Mocoa":"Colombia","Dzibilchaltun":"Mexico","Madre_Selva":"Peru","Rio_Itaya":"Peru","Paracou":"French Guiana","Makiling":"Philippines","Palanan":"Philippines"}
req(set(D.landscape)==set(country),"exact jurisdictions")
D["country"]=D.landscape.map(country);D["p"]=np.divide(D.high,D.n,out=np.full(len(D),np.nan),where=D.n>0)
D["standardized_n"]=D.low+D.high/D.effort_ratio
D["q"]=np.divide(D.high/D.effort_ratio,D.standardized_n,out=np.full(len(D),np.nan),where=D.standardized_n>0)
ok=D.n>0
close("nominal exposure roundtrip",(D.effort_ratio*D.q/(1-D.q+D.effort_ratio*D.q))[ok],D.p[ok])
hist={"sturnira_lilium","artibeus_jamaicensis","platyrrhinus_helleri","uroderma_bilobatum","tonatia_saurophila","artibeus_gnomus"}
source={"rows":len(D),"taxa":D.species.nunique(),"landscapes":D.landscape.nunique(),"panels":D.panel.nunique(),"captures":int(D.n.sum()),
        "exclusions":dict(env["ex"]),"effort_values":D.effort_ratio.value_counts().sort_index().to_dict(),
        "historical_label_rows":int(D.species.isin(hist).sum()),"zero_rows":int((D.n==0).sum())}
emit("B59T_SOURCE",source)
def roster(cut=5,historical=False,equal=False):
    a=D[D.n>=cut].copy()
    if historical:a=a[~a.species.isin(hist)]
    if equal:a=a[np.isclose(a.effort_ratio,1,rtol=0,atol=1e-8)]
    s=a.groupby("species").landscape.nunique()
    a=a[a.species.isin(s[s>=3].index)].copy()
    return a.sort_values(["species","landscape","panel"]).reset_index(drop=True)
arms={"primary":roster(),"min1":roster(1),"min10":roster(10),"min20":roster(20),"historical_excluded":roster(historical=True),"equal_effort":roster(equal=True)}
def support(d):
    return {"rows":len(d),"taxa":int(d.species.nunique()),"landscapes":int(d.landscape.nunique()),"panels":int(d.panel.nunique()),"countries":int(d.country.nunique()),"captures":int(d.n.sum())}
plan={k:{**support(a),"identity_sha256":sha(a[["species","panel","landscape","country","low","high","effort_ratio"]].to_csv(index=False).encode())} for k,a in arms.items()}
save(OUT/"support_plan.json",plan);emit("B59T_SUPPORT",plan)
pd.concat([a.assign(arm=k) for k,a in arms.items()],ignore_index=True).to_csv(OUT/"capture_rosters.csv",index=False)
def cov(a,b):
    return float(np.mean((a-a.mean())*(b-b.mean())))
def means(a,metric,wcol="n"):
    x=a[metric].to_numpy(float);w=a[wcol].to_numpy(float);req(len(x)>0 and np.isfinite(x).all() and (w>0).all(),"valid weights")
    pool=float(w@x/w.sum());land=[];simple=[];N=[];within=[]
    for _,r in a.groupby("landscape"):
        v=r[metric].to_numpy(float);u=r[wcol].to_numpy(float)
        land.append(float(u@v/u.sum()));simple.append(float(v.mean()));N.append(float(u.sum()));within.append(cov(u,v)/u.mean())
    L=float(np.mean(land));E=float(np.mean(simple));between=cov(np.array(N),np.array(land))/np.mean(N);inner=float(np.mean(within))
    close("between decomposition",np.array([pool-L]),np.array([between]));close("within decomposition",np.array([L-E]),np.array([inner]))
    close("total decomposition",np.array([pool-E]),np.array([between+inner]))
    if metric=="p" and wcol=="n":close("raw pooled direct",np.array([pool]),np.array([a.high.sum()/a.n.sum()]))
    return {"P":pool,"L":L,"E":E,"between":between,"within":inner,"delta":pool-E}
def sgn(x):
    return 1 if x>1e-12 else -1 if x< -1e-12 else 0
def flip(a,b):return sgn(a)*sgn(b)<0
def rho(a,b):
    if len(a)<3 or np.ptp(a)<1e-12 or np.ptp(b)<1e-12:return None
    return float(np.corrcoef(rankdata(a),rankdata(b))[0,1])
def stat(a):
    if not len(a):return {"status":"SUPPORT_STOP","species":0}
    x=a.delta.to_numpy(float);ab=abs(x)
    return {"species":len(a),"mean_P":float(a.P.mean()),"mean_E":float(a.E.mean()),"signed_mean_delta":float(x.mean()),"mean_abs_delta":float(ab.mean()),
            "median_abs_delta":float(np.median(ab)),"max_abs_delta":float(ab.max()),"abs_ge_10pp":int((ab>=.1-1e-12).sum()),"abs_ge_20pp":int((ab>=.2-1e-12).sum()),
            "strict_side_flips":int(sum(flip(p-.5,e-.5) for p,e in zip(a.P,a.E))),"rho_P_E":rho(a.P,a.E),
            "mean_abs_between":float(abs(a.between).mean()),"mean_abs_within":float(abs(a.within).mean()),
            "largest":a.assign(abs_delta=ab).nlargest(5,"abs_delta")[["species","landscapes","panels","captures","P","L","E","delta","between","within"]].to_dict("records")}
# Same source panel set for both species; common weights isolate differences in weights.
def matched_pairs(d,metric):
    p=[]
    for a,b in itertools.combinations(sorted(set(d.species)),2):
        x=d[d.species==a];y=d[d.species==b]
        k=x.merge(y,on=["panel","landscape","country"],suffixes=("_a","_b"),validate="one_to_one")
        if k.landscape.nunique()<3:continue
        xa=k[metric+"_a"].to_numpy(float);xb=k[metric+"_b"].to_numpy(float);na=k.n_a.to_numpy(float);nb=k.n_b.to_numpy(float)
        own=float(na@xa/na.sum()-nb@xb/nb.sum());cw=na+nb;common=float(cw@(xa-xb)/cw.sum())
        ee=float(k.assign(gap=xa-xb).groupby("landscape").gap.mean().mean())
        per=(k.assign(gap=xa-xb).groupby("landscape").gap.mean())
        p.append({"species_a":a,"species_b":b,"shared_landscapes":len(per),"shared_panels":len(k),"own_count_contrast":own,"common_count_contrast":common,
            "equal_contrast":ee,"own_minus_common":own-common,"common_minus_equal":common-ee,
            "own_equal_flip":flip(own,ee),"common_equal_flip":flip(common,ee),"own_common_flip":flip(own,common),
            "sign_heterogeneity_across_landscapes":bool((per>1e-12).any() and (per< -1e-12).any())})
    return pd.DataFrame(p)
def pairs_summary(p):
    if not len(p):return {"pairs":0}
    return {"pairs":len(p),"taxa":len(set(p.species_a)|set(p.species_b)),"own_equal_flips":int(p.own_equal_flip.sum()),"common_equal_flips":int(p.common_equal_flip.sum()),
            "own_common_flips":int(p.own_common_flip.sum()),"heterogeneous_sign_pairs":int(p.sign_heterogeneity_across_landscapes.sum()),
            "mean_abs_own_minus_common":float(abs(p.own_minus_common).mean()),"mean_abs_common_minus_equal":float(abs(p.common_minus_equal).mean()),
            "mean_abs_own_minus_equal":float(abs(p.own_count_contrast-p.equal_contrast).mean())}
def cv(d,metric,mode):
    out=[]
    for held,te in d.groupby(mode):
        tr=d[d[mode]!=held];req(not set(tr.landscape)&set(te.landscape),"landscape leakage")
        for sp,r in te.groupby("species"):
            t=tr[tr.species==sp]
            if t.landscape.nunique()<2:continue
            a=means(t,metric)
            for z in r.itertuples():
                pred={k:a[k] if metric=="p" else z.effort_ratio*a[k]/(1-a[k]+z.effort_ratio*a[k]) for k in ["P","L","E"]}
                out.append({"held":held,"species":sp,"landscape":z.landscape,"country":z.country,"panel":z.panel,"n":int(z.n),"p":z.p,"effort_ratio":z.effort_ratio,"train_landscapes":t.landscape.nunique(),
                    **{k:v for k,v in pred.items()}})
    return pd.DataFrame(out)
def losses(d,mode):
    v=d.copy()
    for k in ["P","L","E"]:
        v[k+"_mse"]=(v.p-v[k])**2;z=np.clip(v[k],1e-6,1-1e-6)
        v[k+"_ce"]=-(v.p*np.log(z)+(1-v.p)*np.log1p(-z))
    cols=[k+"_"+j for k in ["P","L","E"] for j in ["mse","ce"]]
    ls=v.groupby(["country","landscape","species"])[cols].mean().groupby(level=[0,1]).mean()
    mean=ls.groupby(level=0).mean().mean() if mode=="country" else ls.mean()
    cw=pd.Series(np.average(v[cols].to_numpy(float),axis=0,weights=v.n),index=cols)
    g=ls.P_mse-ls.E_mse;gg=g.groupby(level=0).mean()
    def avg(t):
        return float(t.groupby(level=0).mean().mean() if mode=="country" else t.mean())
    omit_land=[avg(g.drop(ix)) for ix in g.index] if len(g)>1 else []
    omit_country=[avg(g[g.index.get_level_values(0)!=k]) for k in gg.index] if len(gg)>1 else []
    gain=float(mean.P_mse-mean.E_mse)
    gate=len(g)>=10 and v.species.nunique()>=15 and gain>0 and int((g>0).sum())>=2*len(g)/3 and bool(omit_land) and min(omit_land)>0
    if mode=="country":gate &= len(gg)>=3 and int((gg>0).sum())>=2*len(gg)/3 and bool(omit_country) and min(omit_country)>0
    return {"loss":mean.to_dict(),"count_weighted_loss":cw.to_dict(),"gain":gain,"percent_gain":float(100*gain/mean.P_mse) if mean.P_mse>0 else None,
            "positive_landscapes":int((g>0).sum()),"landscapes":len(g),"positive_countries":int((gg>0).sum()),"countries":len(gg),
            "landscape_gains":{str(k[1]):float(x) for k,x in g.items()},"country_gains":gg.to_dict(),
            "omit_landscape_range":[min(omit_land),max(omit_land)] if omit_land else None,
            "omit_country_range":[min(omit_country),max(omit_country)] if omit_country else None,
            "prediction_boundary_counts":{k:int(((v[k]<1e-6)|(v[k]>1-1e-6)).sum()) for k in ["P","L","E"]},"screen_pass":bool(gate)},v
result={"stage":"B59T observed aggregation and transfer","source":source,"support":plan,"arms":{}}
speciesrows=[];pairrows=[];predrows=[]
for tag,d in arms.items():
    a={}
    for metric,wcol in [("p","n"),("q","n"),("q","standardized_n")]:
        key=metric+"_"+wcol
        r=pd.DataFrame([{"species":s,"landscapes":t.landscape.nunique(),"panels":t.panel.nunique(),"captures":int(t.n.sum()),**means(t,metric,wcol)} for s,t in d.groupby("species")])
        a[key]={"aggregation":stat(r)}
        if len(r):speciesrows.append(r.assign(arm=tag,metric=key))
        if wcol=="n":
            p=matched_pairs(d,metric);a[key]["pair_comparison"]=pairs_summary(p)
            if len(p):pairrows.append(p.assign(arm=tag,metric=key))
            a[key]["transfer"]={}
            for mode in ["landscape","country"]:
                p=cv(d,metric,mode)
                if not len(p):
                    z={"status":"SUPPORT_STOP","rows":0}
                else:
                    z,v=losses(p,mode);cov0=len(p)/len(d);z.update(rows=len(p),taxa=p.species.nunique(),coverage=cov0,
                        status="COMPUTED" if len(set(p.landscape))>=10 and p.species.nunique()>=15 and cov0>=.8 and (mode!="country" or p.country.nunique()>=3) else "SUPPORT_STOP_DESCRIPTIVE_ONLY")
                    z["screen_pass"] &= z["status"]=="COMPUTED"
                    predrows.append(v.assign(arm=tag,metric=key,held_unit=mode))
                a[key]["transfer"][mode]=z
    result["arms"][tag]=a;emit("B59T_ARM",{"arm":tag,**a})
# Separate Italian acoustic source, no effort calibration and no cross-source name merge.
raw=(ROOT/"italy.zip").read_bytes();req(sha(raw)=="2195700e8c905803e9d1fde72f74beb2b71aeab3eb2c01d555b5a30fcd4b45a7","B59S archive")
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    req(z.testzip() is None,"Italian CRC")
    def read(n):
        h=[v for v in z.namelist() if v.endswith(n)];req(len(h)==1,n);return z.read(h[0])
    old=json.loads(read("result.json"));F=pd.read_csv(io.BytesIO(read("conditional_acoustic_rows.csv")))
req(old["audit"]["loss_replay"]=="PASS","B59S result")
L=old["support"]["primary_group"]["labels"];F=F[F.label.isin(L)].copy()
req(len(F)==100 and F.label.nunique()==6 and F["plot"].nunique()==19 and not F.duplicated(["plot","label"]).any(),"B59S fixed support")
F=F.rename(columns={"label":"species","plot":"landscape","ground":"low","canopy":"high","total":"n","y":"p"})
F["panel"]=F.landscape;F["country"]="Italy";F["effort_ratio"]=1.;F["q"]=F.p
stats=[]
for s,t in F.groupby("species"):
    a=means(t,"p");oldrow=next(v for v in old["descriptive"] if v["label"]==s)
    close("Italy old pooled",np.array([a["P"]]),np.array([oldrow["canopy_share_pooled_counts"]]))
    close("Italy old equal",np.array([a["E"]]),np.array([oldrow["canopy_share_equal_plots"]]))
    stats.append({"species":s,"landscapes":len(t),"panels":len(t),"captures":int(t.n.sum()),**a})
z=pd.DataFrame(stats);it={"aggregation":stat(z),"species":stats,"transfer":{}}
for mode in ["landscape","group"]:
    rows=[]
    for h,t in F.groupby(mode):
        tr=F[F[mode]!=h];req(not set(tr.landscape)&set(t.landscape),"Italy held plot")
        for s,r in t.groupby("species"):
            a=tr[tr.species==s]
            if a.landscape.nunique()<5:continue
            v=means(a,"p")
            for q in r.itertuples():rows.append({"held":h,"species":s,"landscape":q.landscape,"country":"Italy","panel":q.panel,"n":int(q.n),"p":q.p,"effort_ratio":1.,"train_landscapes":a.landscape.nunique(),**{k:v[k] for k in ["P","L","E"]}})
    d=pd.DataFrame(rows);q,v=losses(d,"landscape");q["screen_pass"]=False;q["status"]="SINGLE_FOREST_DIAGNOSTIC";q["rows"]=len(d);q["coverage"]=len(d)/len(F);it["transfer"][mode]=q
    predrows.append(v.assign(arm="Italy",metric="p_n",held_unit=mode))
result["Italy"]=it;emit("B59T_ITALY",it)
pd.concat(speciesrows,ignore_index=True).to_csv(OUT/"species_aggregation.csv",index=False)
if pairrows:pd.concat(pairrows,ignore_index=True).to_csv(OUT/"matched_pair_contrasts.csv",index=False)
pd.DataFrame(stats).to_csv(OUT/"italy_aggregation.csv",index=False)
P=pd.concat(predrows,ignore_index=True);P.to_csv(OUT/"held_predictions.csv.gz",index=False,compression={"method":"gzip","mtime":0})
# Verify stored predictions independently from raw held proportions, not a repeat fit.
for (arm,k,mode),v in P.groupby(["arm","metric","held_unit"]):
    for m in ["P","L","E"]:
        close("MSE event replay",v[m+"_mse"].to_numpy(),(v.p-v[m]).to_numpy()**2)
    req(not v.duplicated(["species","panel"]).any(),"unique held rows "+arm)
result["audit"]={"numeric":audit,"predictions":len(P),"score_groups":P.groupby(["arm","metric","held_unit"]).ngroups}
result["limits"]="Recorded capture and acoustic shares only. Layer geometry and detection vary; nominal exposure correction is a sensitivity, not calibration. Same archived capture campaigns, Italy separate single forest. No independent samples/true height or biological preference inferred."
save(OUT/"result.json",result);emit("B59T_AUDIT",result["audit"]);print("B59T_DONE",flush=True)
