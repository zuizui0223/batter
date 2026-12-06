"""MR2 mapped resource assemblage conditional reference; no previous model fit."""
import hashlib,io,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def op(name,pin):
    b=(ROOT/name).read_bytes();req(sha(b)==pin,name+" SHA")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,name+" CRC");return z
def mem(z,n):
    a=[s for s in z.namelist() if s==n or s.endswith("/"+n)];req(len(a)==1,n+" unique");return z.read(a[0])
def tab(z,n,**kw):return pd.read_csv(io.BytesIO(mem(z,n)),**kw)
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
p=Path(__file__).with_name("stage_b58g_resource_geography.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="66b38c8ca253928ca0df858eccaec8f8f882c92b","NW loader")
prefix,sep,_=raw.decode().partition("\ndef run(");req(bool(sep),"source boundary")
ns={"__name__":"mr2_source","__file__":str(p)};exec(compile(prefix,str(p),"exec"),ns)
M=ns["M"];idx=ns["idx"];genera=dict(zip(ns["names"],ns["gen"].astype(str)))
B=op("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90")
C=op("prepared.zip","91a1ad349c8185155aba6c8db1a341923adc9f191b4ba9f44959dc2a25d05450")
R=op("b58r.zip","e1bfbf37db508e7db1f975a7d28bd8bcea2ccea36373674edc6818487ff887b7")
A=tab(C,"reference_geography_ledger.csv",dtype=str,keep_default_na=False)
S=tab(C,"reference_components.csv",dtype=str,keep_default_na=False)
L=tab(B,"fruit_resource_ledger.csv",dtype=str,keep_default_na=False)
P=tab(B,"botanical_area_properties.csv",dtype=str,keep_default_na=False)
N=tab(B,"plant_native_areas.csv",dtype=str,keep_default_na=False)
rg={r.ref_id:set(r.level2.split(";"))-{""} for r in S.itertuples()}
unsafe=set(S.loc[S.unsafe.str.casefold()=="true","ref_id"])
comp=dict(zip(A.reference,A.ref_id));req(len(S)==311 and len(unsafe)==2 and set(L.reference)<=set(comp),"OW reference identity")
L["ref_id"]=L.reference.map(comp)
L=L[(L.bat_range_match=="True")&~L.ref_id.isin(unsafe)].copy()
plant={k:set(g.area) for k,g in N.groupby("accepted_id")}
D=tab(B,"old_world_parent_areas.csv",dtype={"area":str},keep_default_na=False)
D=D[D.area_status=="UNIQUE"].copy()
level={str(r.LEVEL3_COD):str(int(float(r.LEVEL2_COD))) for r in P.itertuples()}
D["group"]=D.area.map(level);req(D.group.notna().all(),"OW area geography")
D=D[D.area.isin(D.area.value_counts().loc[lambda x:x>=5].index)].copy()
req((len(D),D.area.nunique())==(1757,62),"OW area support")
def lists_ow(g,refmin):
    q=L[~L.ref_id.map(lambda r:g in rg[r])]
    req(not any(g in rg[r] for r in q.ref_id),"OW whole-region exclusion")
    out={}
    for s,a in q.groupby("bat"):
        b=a[(a.name_status=="matched")&a.accepted_id.isin(plant)]
        ids=set(b.accepted_id);cov=b.plant.nunique()/a.plant.nunique()
        if len(ids)>=3 and cov>=.8 and b.ref_id.nunique()>=refmin:out[s]=ids
    return out
# Exact previous eligibility and resource-fraction replay, not model refitting.
meta=json.loads(mem(C,"result.json"))
req(sha(mem(C,"features.npz"))==meta["features_sha256"],"OW frozen features")
with np.load(io.BytesIO(mem(C,"features.npz")),allow_pickle=False) as z:
    ar,groups,sp,F=[z[k] for k in ["areas","allgroups","species","foldX"]]
    check=0
    for j,g in enumerate(groups):
        q=lists_ow(str(g),1)
        for i,s in enumerate(sp):
            v=F[j,i];req((s in q)==np.isfinite(v).all(),"OW original eligibility")
            if s in q:
                actual=[sum(a in plant[t] for t in q[s])/len(q[s]) for a in ar]
                req(np.allclose(v,actual,rtol=0,atol=1e-12),"OW exact resource list replay");check+=len(ar)
req(len(sp)==34,"OW original species")
nwD=ns["D"].copy();nwD=nwD[nwD.area.isin(nwD.area.value_counts().loc[lambda v:v>=5].index)].copy();nwD["group"]=nwD.area.map(ns["l2"]).astype(str)
nwplant=ns["areasets"]["native"]
nwL=ns["L"][(ns["L"].Interaction=="Frugivory")&ns["L"].bat.isin(idx)&~ns["L"].RefCode.isin(ns["unsafe"])].copy()
nwL=nwL[nwL.bat.map(lambda s:ns["fam"][idx[s]]=="Phyllostomidae")]
nwrg={r:{str(ns["l2"][a]) for a in v} for r,v in ns["refarea"].items()}
def lists_nw(g,refmin):
    ban=ns["unsafe"]|{r for r,v in nwrg.items() if g in v}
    q=nwL[~nwL.RefCode.isin(ban)]
    req(not any(g in nwrg.get(r,set()) for r in q.RefCode),"NW whole-region exclusion")
    out={}
    for s,a in q.groupby("bat"):
        b=a[(a.status=="matched")&a.accepted_id.isin(nwplant)]
        ids=set(b.accepted_id);cov=b.plant.nunique()/a.plant.nunique()
        if len(ids)>=3 and cov>=.8 and b.RefCode.nunique()>=refmin:out[s]=ids
    return out
def jac(a,b):return len(a&b)/len(a|b) if a|b else None
def co_mat(X):
    A=X.astype(np.int32);return A@A.T
def score(X,J,F,tri,den):
    v=co_mat(X)[tri];req(v.sum()==den,"pair denominator preserved")
    return np.array([v@J/den,v@F/den])
def groups_of(keys):
    return [np.array([i for i,k in enumerate(keys) if k==v],int) for v in sorted(set(keys))]
def null(X,J,F,keys,seed):
    n,c=X.shape;tri=np.triu_indices(n,1);den=int((X.sum(0)*(X.sum(0)-1)//2).sum())
    blocks=groups_of(keys);pp=[(i,j) for b in blocks for i,j in itertools.combinations(b,2)]
    active=[(i,j) for i,j in pp if (X[i]&~X[j]).any() and (X[j]&~X[i]).any()]
    moved=set(i for a in active for i in a)
    if n<3 or not den or not active:
        return dict(status="NO_NONTRIVIAL_TRADE",movable_bats=sorted(moved))
    row=X.sum(1);col=X.sum(0);block_counts=[X[b].sum(0) for b in blocks]
    chains=[];changed=set();trades=0
    for chain in range(2):
        rng=np.random.default_rng([seed,chain]);Y=X.copy();draw=[]
        def step(k):
            nonlocal trades
            for _ in range(k):
                i,j=pp[rng.integers(len(pp))]
                a=np.flatnonzero(Y[i]&~Y[j]);b=np.flatnonzero(Y[j]&~Y[i])
                if not len(a) or not len(b):continue
                u=np.r_[a,b];rng.shuffle(u);p,q=u[:len(a)],u[len(a):]
                if set(p)!=set(a):changed.update([i,j]);trades+=1
                Y[i,u]=False;Y[j,u]=False;Y[i,p]=True;Y[j,q]=True
        step(30*n)
        for _ in range(128):
            step(6*n)
            req(np.array_equal(Y.sum(1),row) and np.array_equal(Y.sum(0),col),"fixed margins")
            req(all(np.array_equal(Y[b].sum(0),v) for b,v in zip(blocks,block_counts)),"block cell totals")
            draw.append(score(Y,J,F,tri,den))
        chains.append(np.array(draw))
    Z=np.vstack(chains);mu=Z.mean(0);sd=Z.std(0,ddof=1);gap=abs(chains[0].mean(0)-chains[1].mean(0))
    # Exact identity of degree and genus class constraints above; no inferential p.
    good=sd[0]>1e-10 and gap[0]<=max(.01,.5*sd[0]) and gap[1]<=max(.01,.5*sd[1])
    obs=score(X,J,F,tri,den)
    return dict(status="INFORMATIVE" if good else "DEGENERATE_OR_CHAIN_SENSITIVE",mean=mu.tolist(),sd=sd.tolist(),chain_mean_gap=gap.tolist(),observed=obs.tolist(),delta=(obs-mu).tolist(),geographic_increment_delta=float((obs[0]-obs[1])-(mu[0]-mu[1])),movable_bats=sorted(changed),trades=trades)
def run(tag,D,make,plants,seed):
    pair_rows=[];audit=[];area_input=[];records=[];all_co=[]
    for g,v in D.groupby("group",sort=True):
        ext=make(g,2)
        for a,df in v.groupby("area",sort=True):
            cells=df.parent_id.to_numpy(int)
            bats=sorted(ext)
            req(all(s in idx for s in bats),"mapped taxonomy")
            X0=M[[idx[s] for s in bats]][:,cells].astype(bool) if bats else np.zeros((0,len(cells)),bool)
            used=X0.any(1);b0=[s for s,k in zip(bats,used) if k];X0=X0[used]
            avail=[{t for t in ext[s] if a in plants[t]} for s in b0]
            cm=co_mat(X0)
            for i,j in itertools.combinations(range(len(b0)),2):
                o=int(cm[i,j])
                if not o:continue
                aa,bb=avail[i],avail[j];s,t=b0[i],b0[j]
                all_co.append(dict(area=a,group=g,a=s,b=t,co_parent_count=o,shared_present=len(aa&bb),union_present=len(aa|bb),a_native_present=len(aa),b_native_present=len(bb)))
                pair_rows.append(dict(area=a,group=g,a=s,b=t,co_parent_count=o,both_nonempty=bool(aa and bb),full_jaccard=jac(ext[s],ext[t]),regional_jaccard=jac(aa,bb),shared_present=len(aa&bb)))
            keep=np.array([bool(z) for z in avail],bool)
            b=[s for s,k in zip(b0,keep) if k];X=X0[keep];local=[z for z,k in zip(avail,keep) if k]
            den=int((X.sum(0)*(X.sum(0)-1)//2).sum())
            audit.append(dict(area=a,group=g,parents=len(cells),external_eligible=len(bats),mapped_species=len(b0),with_documented_regional_food=len(b),no_documented_regional_food=len(b0)-len(b),pair_incidences=den))
            if len(b)<2 or den==0:continue
            tri=np.triu_indices(len(b),1)
            J=np.array([jac(local[i],local[j]) for i,j in zip(*tri)])
            F=np.array([jac(ext[b[i]],ext[b[j]]) for i,j in zip(*tri)])
            # All mapped eligible species included, even pairs with zero observed co-membership.
            for k,(i,j) in enumerate(zip(*tri)):
                area_input.append(dict(area=a,group=g,a=b[i],b=b[j],co_parent_count=int((X[i]&X[j]).sum()),n_a=int(X[i].sum()),n_b=int(X[j].sum()),regional_jaccard=J[k],full_jaccard=F[k],genus_a=genera[b[i]],genus_b=genera[b[j]],degree_a=len(ext[b[i]]),degree_b=len(ext[b[j]])))
            keys={"unrestricted":["all"]*len(b),"genus":[genera[s] for s in b],"genus_degree":[genera[s]+"|"+str(int(np.floor(np.log2(len(ext[s]))))) for s in b]}
            obs=score(X,J,F,tri,den)
            rec=dict(area=a,group=g,parents=len(cells),bats=b,pair_incidences=den,regional_overlap=float(obs[0]),full_overlap=float(obs[1]))
            for k,name in enumerate(keys):
                z=null(X,J,F,keys[name],seed+len(records)*17+k)
                z["moved_species"]=[b[i] for i in z.pop("movable_bats")]
                rec[name]=z
            records.append(rec)
    pd.DataFrame(audit).to_csv(OUT/(tag+"_area_support.csv"),index=False)
    pd.DataFrame(area_input).to_csv(OUT/(tag+"_all_opportunity_pairs.csv"),index=False)
    p=pd.DataFrame(pair_rows);p.to_csv(OUT/(tag+"_co_mapped_pairs.csv"),index=False)
    (OUT/(tag+"_area_nulls.json")).write_text(dump(records))
    if tag=="new_world":
        old=tab(R,"primary_pair_area_resources.csv",dtype={"area":str,"group":str})
        new=pd.DataFrame(all_co)
        k=["area","group","a","b"];v=["co_parent_count","shared_present","union_present","a_native_present","b_native_present"]
        aa=old.set_index(k).sort_index();bb=new.set_index(k).sort_index()
        req(aa.index.equals(bb.index) and np.array_equal(aa[v].to_numpy(),bb[v].to_numpy()),"B58R exact primary co-mapped rows replay")
    def geo_weights(d):
        d=d.copy();w=d.co_parent_count/d.groupby(["group","area"]).co_parent_count.transform("sum")
        return w/d.groupby("group").area.transform("nunique")/d.group.nunique()
    both=p[p.both_nonempty].copy()
    if len(both):
        w_all=geo_weights(p);req(abs(w_all.sum()-1)<1e-10,"opportunity weights");w=w_all.loc[both.index];w=w/w.sum()
        co=dict(rows=len(p),both_rows=len(both),species=len(set(p.a)|set(p.b)),pairs=p[["a","b"]].drop_duplicates().shape[0],areas=p.area.nunique(),groups=p.group.nunique(),full_jaccard=float(w@both.full_jaccard),regional_jaccard=float(w@both.regional_jaccard),zero_shared=float(w@(both.shared_present==0)),new_zero=float(w@((both.shared_present==0)&(both.full_jaccard>0))))
    else:co=dict(rows=len(p),both_rows=0)
    summaries={}
    for name in ["unrestricted","genus","genus_degree"]:
        info=[r for r in records if r[name]["status"]=="INFORMATIVE"]
        g0={g:[r for r in info if r["group"]==g] for g in sorted({r["group"] for r in info})}
        good={g:a for g,a in g0.items() if len(a)>=2}
        q=[r for a in good.values() for r in a]
        effects={g:float(np.mean([r[name]["delta"][0] for r in a])) for g,a in good.items()}
        effects_all={g:float(np.mean([r[name]["delta"][0] for r in a])) for g,a in g0.items()}
        moved=set(s for r in q for s in r[name]["moved_species"]);bats=set(s for r in q for s in r["bats"])
        val=float(np.mean(list(effects.values()))) if effects else None
        loo=[float(np.mean([v for g,v in effects.items() if g!=h])) for h in effects] if len(effects)>1 else []
        sup=len(good)>=4 and len(q)>=10 and len(bats)>=10 and len({genera[s] for s in moved})>=5
        sign=int(np.sign(val)) if val is not None else 0
        agree=sum(int(np.sign(v))==sign for v in effects.values()) if sign else 0
        screen=bool(sup and sign and agree*3>=2*len(good) and loo and all(np.sign(v)==sign for v in loo))
        summaries[name]=dict(status="SUPPORT_PASS" if sup else "SUPPORT_STOP",informative_areas=len(info),informative_groups=len(g0),qualified_groups=len(good),qualified_areas=len(q),represented_bats=len(bats),movable_species=len(moved),movable_genera=len({genera[s] for s in moved}),informative_pair_incidence_fraction=float(sum(r["pair_incidences"] for r in info)/sum(r["pair_incidences"] for r in records)) if records else 0,all_group_means=effects_all,qualified_group_means=effects,mean_delta=val,sign=sign,agree_groups=agree,loo_range=[min(loo),max(loo)] if loo else None,screen=screen)
    return dict(areas_total=D.area.nunique(),groups_total=D.group.nunique(),parents_total=len(D),resource_supported_assemblages=len(records),co_mapped_descriptive=co,nulls=summaries)
nw=run("new_world",nwD,lists_nw,nwplant,20261206)
ow=run("old_world",D,lists_ow,plant,20271206)
a=nw["nulls"]["genus_degree"];b=ow["nulls"]["genus_degree"]
result=dict(stage="MR2",status="COMPUTED",ow_previous_resource_fraction_values_replayed=check,new_world=nw,old_world=ow,primary_recurrence=bool(a["screen"] and b["screen"] and a["sign"]==b["sign"] and a["qualified_groups"]+b["qualified_groups"]>=8),limits="Mapped-range co-membership, documented external partners and native checklists only; null preserves exact margins and taxonomic/list-degree classes but not range geometry. No p values, actual interaction, competition, functional equivalence or vertical utilization claim.")
(OUT/"result.json").write_text(dump(result));print("MR2_RESULT",dump(result),flush=True)
