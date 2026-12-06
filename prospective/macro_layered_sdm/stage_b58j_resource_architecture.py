"""B58J: food-plant architecture/stature increments on exact B58H fold lists."""
import hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).with_name("stage_b58g_resource_geography.py")
raw=p.read_bytes()
assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="66b38c8ca253928ca0df858eccaec8f8f882c92b"
prefix,sep,_=raw.decode().partition("\ndef run(")
assert sep
exec(compile(prefix,str(p),"exec"),globals())
H=loadz("b58h.zip","ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937",["result.json","frugivory_primary_fold_losses.csv","nectarivory_min10_fold_losses.csv"])
I=loadz("tallo.zip","52f25e901028c8573940428467de2d219ee94cd87f021f577347df63c4ac2a07",["result.json","resource_plant_stature.csv","neobat_lifeform_ledger.csv"])
G=loadz("gift.zip","9869365a75a854b42265958207c8b5389a7090ec029f4fe9ae6af5af7335bb1b",["result.json","gift_resource_heights.csv"])
old=json.loads(H["result.json"]);require(json.loads(I["result.json"])["status"]=="PASS" and json.loads(G["result.json"])["status"]=="PASS","source gates")
P=csv(I["resource_plant_stature.csv"],dtype={"accepted_id":str},keep_default_na=False)
L0=csv(I["neobat_lifeform_ledger.csv"],dtype=str,keep_default_na=False)
Q=csv(G["gift_resource_heights.csv"],dtype={"accepted_id":str},keep_default_na=False)
require(len(P)==367 and P.accepted_id.is_unique and len(Q)==211 and Q.accepted_id.is_unique and len(L0)==1840,"exact stature sources")
require(set(Q.accepted_id)<=set(P.accepted_id),"gift identities")
family=P.set_index("accepted_id").family.to_dict()
forms={"Tree":1.,"Palm-tree":1.,"Shrub":-1.,"Herb":-1.,"Vine":0.,"Succulent":0.}
require(set(L0.LifeForm)<=set(forms)|{"NA",""},"literal lifeform vocabulary")
l2refs={r:{l2[a] for a in v} for r,v in refarea.items()}
def same(x,y,msg):require(np.allclose(x,y,atol=1e-10,rtol=1e-10),msg)
def finite(x):return np.isfinite(np.asarray(x)).all()
def build_height(tag):
    if tag=="gift":
        a=Q[["accepted_id","height_m"]].copy();a.height_m=pd.to_numeric(a.height_m,errors="coerce")
    else:
        a=P[["accepted_id","Tallo_newworld_native_n","Tallo_newworld_native_median_m"]].copy()
        a=a[pd.to_numeric(a.Tallo_newworld_native_n,errors="coerce")>=5].copy()
        a["height_m"]=pd.to_numeric(a.Tallo_newworld_native_median_m,errors="coerce")
    require((a.height_m>0).all() and finite(a.height_m),"positive heights")
    a=a.sort_values("accepted_id");ids=a.accepted_id.to_numpy(str);z=np.log(a.height_m.to_numpy(float));z=(z-z.mean())/z.std()
    fam0=np.array([family[p] for p in ids]);res=z.copy()
    for f in sorted(set(fam0)):
        k=fam0==f;res[k]-=z[k].mean()
    return ids,z,res,fam0
HEIGHTS={t:build_height(t) for t in ["gift","tallo"]}
def prepare_base(x,y,tr,te):
    # Train-only affine duplicate rule, same constant rule as B58H.
    a=x[tr];q=x[te];mu=a.mean(0);sd=a.std(0);keep=[];zs=[]
    for j in range(a.shape[1]):
        if sd[j]<=1e-12:continue
        v=(a[:,j]-mu[j])/sd[j]
        if any(min(np.max(abs(v-w)),np.max(abs(v+w)))<=1e-12 for w in zs):continue
        keep.append(j);zs.append(v)
    A=np.column_stack([np.ones(tr.sum()),*zs])
    B=np.c_[np.ones(te.sum()),(q[:,keep]-mu[keep])/sd[keep]]
    reg=np.r_[0,np.full(len(keep),.05)]
    C=np.linalg.solve(A.T@A/len(A)+np.diag(reg),np.eye(A.shape[1]))
    b=C@(A.T@y[tr]/len(A));pred=B@b
    return {"A":A,"B":B,"inv":C,"beta":b,"pred":pred,"train_y":y[tr],"test_y":y[te],"tr":tr,"te":te,
            "base_loss":float(np.mean((y[te]-pred)**2)),"keep":keep}
def augmented(base,h):
    # Exact single-column ridge update for all permutations at once.
    h=np.asarray(h,float)
    if h.ndim==1:h=h[:,None]
    tr,te=base["tr"],base["te"];A,B,C,b,pred=(base[k] for k in ["A","B","inv","beta","pred"])
    mu=h[tr].mean(0);sd=h[tr].std(0);good=sd>1e-12
    sd=np.where(good,sd,1.)
    z=(h[tr]-mu)/sd;q=(h[te]-mu)/sd
    for j in range(1,A.shape[1]):
        good&=(np.minimum(np.max(abs(z-A[:,j,None]),axis=0),np.max(abs(z+A[:,j,None]),axis=0))>1e-12)
    cross=A.T@z/len(A);u=C@cross
    den=(z*z).mean(0)+.05-(cross*u).sum(0)
    require((den[good]>0).all(),"positive ridge Schur complement")
    rhs=z.T@base["train_y"]/len(A)-cross.T@b
    slope=np.divide(rhs,den,out=np.zeros_like(rhs),where=good)
    pr=pred[:,None]+(q-B@u)*slope
    loss=np.mean((base["test_y"][:,None]-pr)**2,axis=0)
    return loss,good
def direct_check(base,feature,loss):
    x=feature[base["tr"]];sd=x.std()
    if sd<=1e-12:return
    z=(x-x.mean())/sd
    if any(min(np.max(abs(z-v)),np.max(abs(z+v)))<=1e-12 for v in base["A"].T[1:]):return
    A=np.c_[base["A"],z];B=np.c_[base["B"],(feature[base["te"]]-x.mean())/sd]
    beta=np.linalg.solve(A.T@A/len(A)+np.diag(np.r_[0,np.full(A.shape[1]-1,.05)]),A.T@base["train_y"]/len(A))
    same(np.mean((base["test_y"]-B@beta)**2),loss,"rank-one direct ridge")
def summary(rows,original,areas,foldgroups):
    if not rows:return {"status":"EMPTY","pairs":0,"coverage":0.}
    t=pd.DataFrame(rows);n=t.groupby("level2").bat.nunique();good=set(n[n>=10].index)
    q=t.groupby("level2")[["baseline","full","residual_full"]].mean();s=t.groupby("bat")[["baseline","full","residual_full"]].mean()
    dif=q.baseline-q.full;d2=q.baseline-q.residual_full;cov=len(t)/len(original)
    ac=sum(int((foldgroups==k).sum()) for k in good)/sum(int((foldgroups==k).sum()) for k in set(original.level2))
    out={"status":"BROAD_SUPPORT_PASS" if cov>=.8 and len(good)>=8 and ac>=.8 else "BROAD_SUPPORT_STOP",
         "pairs":len(t),"original_pairs":len(original),"coverage":cov,"folds":len(q),"qualifying_folds":len(good),"held_area_coverage":ac,
         "species":t.bat.nunique(),"median_list_coverage":float(t.list_coverage.median()),"baseline":float(q.baseline.mean()),"full":float(q.full.mean()),
         "mean_gain":float(dif.mean()),"positive_folds":int((dif>0).sum()),"positive_species":int((s.baseline>s.full).sum()),
         "family_residual_full":float(q.residual_full.mean()),"family_residual_gain":float(d2.mean()),"family_residual_positive_folds":int((d2>0).sum()),
         "nonconstant_independent_feature_pairs":int(t.feature_independent.sum()),"fold_gains":dif.to_dict()}
    return out
def run(tag,typ,setting,filename):
    prev=old[tag];sp=prev["species"];ar=prev["areas"];gg=np.array([l2[a] for a in ar])
    original=csv(H[filename],dtype={"level2":str},keep_default_na=False)
    require(len(original)==prev["strict"]["eligible_pairs"] and not original.duplicated(["bat","level2"]).any(),"stored fold pairs")
    geo=D[D.area.isin(ar)].groupby("area")[BASE].mean().loc[ar].to_numpy()
    Y=np.array([[M[idx[s],D.loc[D.area==a,"parent_id"].to_numpy(int)].mean() for a in ar] for s in sp])
    plant=areasets["native"]
    all_rows=[];audit=[]
    rng=np.random.default_rng(SEED)
    nulls={}
    for source,(ids,z,res,fam0) in HEIGHTS.items():
        pools=[np.flatnonzero(fam0==g) for g in sorted(set(fam0))]
        move=[p for p in pools if len(p)>1 and np.ptp(res[p])>1e-12]
        mat=np.tile(res[:,None],(1,DRAWS))
        for j in range(DRAWS):
            for p in move:mat[p,j]=res[rng.permutation(p)]
        nulls[source]={"vectors":mat,"moves":sum(map(len,move)),"groups":len(move)}
    nstats={}
    for group in sorted(original.level2.unique()):
        te=gg==group;tr=~te
        ban=unsafe|{r for r,v in l2refs.items() if group in v}
        ext=L[(L.Interaction==typ)&~L.RefCode.isin(ban)&L.bat.isin(sp)]
        el=L0[(L0.status=="matched")&~L0.RefCode.isin(ban)]
        require(not ext.RefCode.isin(ban).any() and not el.RefCode.isin(ban).any(),"held group no records")
        life={}
        for p,q in el.groupby("accepted_id"):
            v=set(q.LifeForm)&set(forms)
            if len(v)==1:life[p]=forms[next(iter(v))]
        for row in original[original.level2==group].itertuples():
            i=sp.index(row.bat);y=Y[i];q=ext[ext.bat==row.bat]
            ok=q[(q.status=="matched")&q.accepted_id.isin(plant)]
            ids=sorted(set(ok.accepted_id));require(len(ids)==int(row.native_ids),"exact B58H list length")
            coverage=ok.plant.nunique()/q.plant.nunique();require(len(ids)>=3 and coverage>=.8,"strict list support")
            V=np.array([[float(a in plant[p]) for p in ids] for a in ar])/len(ids)
            R=V.sum(1)
            same(np.mean((y[te]-ridge(geo[tr],y[tr],geo[te]))**2),float(row.CF),"B58H CF replay")
            xx=np.c_[geo,R];same(np.mean((y[te]-ridge(xx[tr],y[tr],xx[te]))**2),float(row.CFR),"B58H CFR replay")
            for source in ["lifeform","gift","tallo"]:
                if source=="lifeform":
                    known=np.array([p in life for p in ids]);feat=np.array([life.get(p,0.) for p in ids])
                    K=V[:,known].sum(1);f=V@feat;fres=f.copy()
                    heights=None
                else:
                    hs,z,res,fam0=HEIGHTS[source];pos={p:j for j,p in enumerate(hs)}
                    known=np.array([p in pos for p in ids])
                    K=V[:,known].sum(1)
                    W=np.zeros((len(ar),len(hs)))
                    for j,p in enumerate(ids):
                        if p in pos:W[:,pos[p]]=V[:,j]
                    f=W@z;fres=W@res;heights=W
                nk=int(known.sum());cov=nk/len(ids)
                audit.append({"mode":tag,"bat":row.bat,"level2":group,"source":source,"list_n":len(ids),"known_n":nk,"coverage":cov})
                cutoffs=[.8] if source=="lifeform" else [.5,.25,.75]
                for cutoff in cutoffs:
                    if nk<3 or cov<cutoff:continue
                    base=prepare_base(np.c_[geo,R,K],y,tr,te)
                    loss,ind=augmented(base,f);loss2,_=augmented(base,fres)
                    direct_check(base,f,loss[0]);direct_check(base,fres,loss2[0])
                    all_rows.append({"mode":tag,"source":source,"cutoff":cutoff,"level2":group,"bat":row.bat,"list_coverage":cov,"list_n":len(ids),"known_n":nk,
                         "original_CFR":float(row.CFR),"baseline":base["base_loss"],"full":float(loss[0]),"residual_full":float(loss2[0]),"feature_independent":bool(ind[0])})
                    if source in HEIGHTS and cutoff==.5:
                        # Null holds source-known flags and resource geometry fixed; one shuffle across all folds.
                        mat=nulls[source]["vectors"];nl,_=augmented(base,heights@mat)
                        nstats.setdefault(source,{}).setdefault(group,[]).append(base["base_loss"]-nl)
    result={}
    pd.DataFrame(audit).to_csv(OUT/f"{tag}_coverage.csv",index=False)
    pd.DataFrame(all_rows).to_csv(OUT/f"{tag}_fold_losses.csv",index=False)
    for src in ["lifeform","gift","tallo"]:
        result[src]={}
        for cut in ([.8] if src=="lifeform" else [.5,.25,.75]):
            rows=[r for r in all_rows if r["source"]==src and r["cutoff"]==cut]
            a=summary(rows,original,ar,gg)
            if src in nstats and cut==.5:
                folds=nstats[src];v=np.mean([np.mean(x,axis=0) for x in folds.values()],axis=0)
                ob=a["family_residual_gain"]
                a["family_height_null"]={"observed":ob,"mean":float(v.mean()),"ci95":np.quantile(v,[.025,.975]).tolist(),
                     "upper_rank":float((1+(v>=ob-1e-12).sum())/(DRAWS+1)) if np.std(v)>1e-12 else None,
                     "movable_plants":nulls[src]["moves"],"families":nulls[src]["groups"],"draws":DRAWS}
                pd.DataFrame({"gain":v}).to_csv(OUT/f"{tag}_{src}_family_height_null.csv",index=False)
            result[src][str(cut)]=a
            print("B58J_ARM",tag,src,cut,report({k:v for k,v in a.items() if k!="fold_gains"}),flush=True)
    return result
out={"stage":"B58J exploratory","original_H1_H2_supported":False,"source_counts":{k:len(v[0]) for k,v in HEIGHTS.items()},
    "fruit":run("fruit","Frugivory","primary","frugivory_primary_fold_losses.csv")}
(OUT/"fruit_only.json").write_text(report(out))
out["nectar_secondary"]=run("nectar_secondary","Nectarivory","min10","nectarivory_min10_fold_losses.csv")
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("B58J_DONE",flush=True)
