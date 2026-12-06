"""B58D exploratory taxonomic/diet decomposition and measured-trait bridges.
Reads only pinned B58/B54/B55/B57 archives; no field-study refit."""
import hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
import stage_b58b_score as b

ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(ok,msg):
    if not bool(ok):raise ValueError(msg)
def sha(x):return hashlib.sha256(x).hexdigest()
def recover(file,pin,ns):
    v=(ROOT/file).read_bytes();require(sha(v)==pin,file+" hash")
    with zipfile.ZipFile(io.BytesIO(v)) as z:
        require(z.testzip() is None,file+" CRC")
        out={}
        for n in ns:
            hits=[x for x in z.namelist() if x.endswith(n)];require(len(hits)==1,n+" unique")
            out[n]=z.read(hits[0])
        return out
def dump(x):return json.dumps(x,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
def close(x,y,msg,tol=1e-8):require(np.allclose(x,y,rtol=1e-7,atol=tol),msg)
def quant(x):
    x=np.asarray(x);x=x[np.isfinite(x)]
    return np.quantile(x,[.025,.975]).tolist() if len(x)>=.95*b.NBOOT else None
S=recover("scores.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65",["h1_parent_results.csv","result.json"])
P=recover("support.zip","6981b04e908f48593262c2e379a01ba07afde86df25c3368a9a523ee04b708ea",["support_plan.json"])
C=recover("b58c.zip","1bec5b2d55a3676722cdd0837480ccea1bea4b76c3407000c547e55973579154",["result.json"])
R=recover("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])["all_bat_range_cache.npz"]
T=recover("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a",["strategy_source_mapping.json"])
V=recover("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","sensory_source_rows.csv","result.json"])
p=json.loads(P["support_plan.json"]);old=json.loads(S["result.json"]);c=json.loads(C["result.json"])
require(sha(P["support_plan.json"])==old["support_plan_sha256"],"support hash")
require(sha(R)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R),allow_pickle=False) as a:
    names=a["names"];fam=a["family"];gen=a["genus"]; M0=np.unpackbits(a["packed"],axis=1,count=51120)
require(len(names)==1141 and len(set(names))==1141 and M0.shape==(1141,51120),"range shape")
d=pd.read_csv(io.BytesIO(S["h1_parent_results.csv"])).sort_values("parent_id").reset_index(drop=True)
require(len(d)==3774 and d.parent_id.is_unique,"exact H1 roster")
M=sparse.csr_matrix(M0[:,d.parent_id.to_numpy(int)].T.astype(float))
Sall=np.asarray(M.sum(1)).ravel();close(Sall,d.richness,"mapped richness")
Ytotal=np.log1p(Sall);close(Ytotal,d.log_all_richness,"log richness")
loc={n:i for i,n in enumerate(names)}
st=np.full(len(names),"unknown",dtype="U12");diet=st.copy()
sr=json.loads(T["strategy_source_mapping.json"]);require(len(sr)==1035,"strategy count")
for a in sr:
    j=loc[a["species"]];require(st[j]=="unknown" and a["family"]==fam[j] and a["genus"]==gen[j],"exact taxonomy")
    v=np.asarray(a["diet"],float);close(v.sum(),1,"diet normalization")
    require((v>=0).all(),"diet nonnegative");st[j]=a["stratum"]
    pure=np.flatnonzero(np.isclose(v,1,atol=1e-12,rtol=0))
    diet[j]=["plant","vertebrate","invertebrate"][pure[0]] if len(pure)==1 else "mixed"
known=st!="unknown";ar=st=="Ar"
require({k:int((st==k).sum()) for k in ["A","Ar","G","S"]}=={"A":678,"Ar":282,"G":15,"S":60},"label census")
for k in ["A","Ar","G","S"]:close(np.asarray(M[:,st==k].sum(1)).ravel(),d["count_"+k],"stratum replay "+k)
close(np.asarray(M[:,~known].sum(1)).ravel(),d.unknown_richness,"unknown replay")
fine=pd.read_csv(io.BytesIO(V["fine_trait_mapping.csv"]));require(fine.species.is_unique and set(fine.species)==set(names),"fine source join")
fine=fine.set_index("species").loc[names];require(np.array_equal(fine.family,fam) and np.array_equal(fine.genus,gen),"fine taxonomy")
src57=json.loads(V["result.json"])["source"]
def combine_groups(*cols):return np.array(["|".join(x) for x in zip(*cols)])
fd=combine_groups(fam,diet);fdg=combine_groups(fam,diet,gen);fds=combine_groups(fam,diet,st);fdsg=combine_groups(fam,diet,st,gen)
def groups(k):
    return [np.flatnonzero(k==g) for g in sorted(set(k))]
def reference(z,k):
    a=np.zeros_like(z,dtype=float)
    for ix in groups(k):a[ix]=np.mean(z[ix],axis=0)
    return a
def design(a,cols,grain):
    w=b.weight(a,grain);x=a[cols].to_numpy(float);mu,sd=b.moments(x,w)
    require((sd>1e-12).all(),"nonconstant frozen design")
    A=np.c_[np.ones(len(a)),(x-mu)/sd];Aw=A*np.sqrt(w)[:,None]
    require(np.linalg.matrix_rank(Aw)==A.shape[1],"full design rank")
    L=np.linalg.pinv(Aw)[cols.index(b.F)+1]*np.sqrt(w)
    return w,x,sd,L
def slopes_boot(a,cols,grain,Y,components):
    # Y shape [cell,axis]; components [cell,axis,component]; common total outcome scale.
    w,x,xs,L=design(a,cols,grain);ym,ys=b.moments(Y,w)
    if np.any(ys<=1e-12):return None,None
    close(components.sum(-1),Y,"component closure")
    z=np.concatenate([Y[:,:,None],components],axis=2)
    obs=np.einsum("i,iaj->aj",L,z)/ys[:,None]
    close(obs[:,1:].sum(1),obs[:,0],"slope closure")
    nx=len(cols);na,nc=obs.shape
    X=(x-w@x)/xs;Z=((z-np.einsum("i,iaj->aj",w,z))/ys[None,:,None]).reshape(len(a),-1)
    D=np.c_[np.ones(len(a)),X,Z];bid,inv=np.unique(b.blocks(a,10),return_inverse=True)
    rng=np.random.default_rng(np.random.SeedSequence([b.SEED,b.REGIONS.index(a.region.iloc[0])]))
    cnt=rng.multinomial(len(bid),np.full(len(bid),1/len(bid)),size=b.NBOOT)
    ms=np.stack([D[inv==k].T@(w[inv==k,None]*D[inv==k]) for k in range(len(bid))])
    zz=np.einsum("bi,ijk->bjk",cnt,ms);zz=zz/zz[:,0,0,None,None]
    m=zz[:,0,1:];cv=zz[:,1:,1:]-m[:,:,None]*m[:,None,:]
    XX=cv[:,:nx,:nx];XY=cv[:,:nx,nx:];sd=np.sqrt(np.maximum(np.diagonal(cv,axis1=1,axis2=2),0))
    yi=nx+np.arange(na)*nc;j=cols.index(b.F);draw=np.full((b.NBOOT,na,nc),np.nan)
    for k in range(b.NBOOT):
        if np.any(sd[k,:nx]<=1e-12) or np.any(sd[k,yi]<=1e-12):continue
        ev=np.linalg.eigvalsh(XX[k])
        if ev[0]<=max((max(len(a),nx+1)*np.finfo(float).eps)**2*max(1.,ev[-1]),ev[-1]*1e-13):
            wb=w*cnt[k,inv];take=wb>0;wb=wb[take]/wb[take].sum();xx=x[take];yy=Y[take];za=z[take]
            xm,xxs=b.moments(xx,wb);mm,yys=b.moments(yy,wb)
            if np.any(xxs<=1e-12) or np.any(yys<=1e-12):continue
            A=np.c_[np.ones(len(xx)),(xx-xm)/xxs]*np.sqrt(wb)[:,None]
            if np.linalg.matrix_rank(A)!=A.shape[1]:continue
            rr=((za-np.einsum("i,iaj->aj",wb,za))/yys[None,:,None]).reshape(len(xx),-1)
            draw[k]=np.linalg.lstsq(A,rr*np.sqrt(wb)[:,None],rcond=None)[0][j+1].reshape(na,nc)
        else:
            try:draw[k]=np.linalg.solve(XX[k],XY[k])[j].reshape(na,nc)*sd[k,j]/sd[k,yi,None]
            except np.linalg.LinAlgError:continue
    good=np.isfinite(draw[:,0,0]);close(draw[good,:,1:].sum(-1),draw[good,:,0],"draw closure")
    return obs,draw
def permutation(z,group,coef,seed,obs):
    # coef[species,axis] multiplies vector labels; fixed design and response SD.
    pools=[ix for ix in groups(group) if len({tuple(x) for x in z[ix]})>1]
    rng=np.random.default_rng(seed);draw=[];seen=set()
    for _ in range(b.NNULL):
        ix=np.arange(len(z))
        for p in pools:ix[p]=rng.permutation(p)
        seen.add(sha(ix.tobytes()))
        draw.append(np.sum(coef*z[ix],axis=0))
    q=np.asarray(draw);mu=q.mean(0);sd=q.std(0)
    return q,{"movable_taxa":sum(map(len,pools)),"groups":len(pools),"distinct_index_permutations":len(seen),
              "observed":np.asarray(obs).tolist(),"mean":mu.tolist(),"sd":sd.tolist(),
              "degenerate_axes":(sd<=1e-12).tolist()}
def null_summary(q,obs):
    q=np.asarray(q);obs=np.asarray(obs);mu=q.mean(0);sd=q.std(0);ok=sd>1e-12
    p=[None]*len(obs)
    if ok.any():
        mx=np.max(np.abs((q[:,ok]-mu[ok])/sd[ok]),axis=1)
        for j in np.flatnonzero(ok):p[j]=float((1+(mx>=abs((obs[j]-mu[j])/sd[j])).sum())/(len(q)+1))
    return {"observed":obs.tolist(),"null_mean":mu.tolist(),"null_ci95":np.quantile(q,[.025,.975],axis=0).T.tolist(),
            "p_maxT":p,"null_sd":sd.tolist()}
def pack_regions(co,dr,axes,parts,regional):
    q=np.mean(np.stack(dr),axis=0);m=np.mean(np.stack(co),axis=0)
    return {"regions":regional,"mean":{a:{k:{"F":float(m[i,j]),"ci95":quant(q[:,i,j]),
            "positive_regions":int(sum(x[i,j]>0 for x in co))} for j,k in enumerate(parts)} for i,a in enumerate(axes)},
            "omit_region":{r:np.delete(np.stack(co),i,0).mean(0).tolist() for i,r in enumerate(regional)} if len(co)>1 else {}}
def ar_analysis():
    ro=p["arms"]["primary"]["h1"];co=[];dr=[];regional={};joint={};nulls={"family_diet":[],"family_diet_genus":[]};obs={k:[] for k in nulls};details={k:{} for k in nulls}
    tax_f=sorted(set(fam));diet_g=["plant","vertebrate","invertebrate","mixed"]
    for r in b.support_regions(ro):
        ids=np.flatnonzero(d.region.to_numpy()==r);a=d.iloc[ids];cols=ro[r]["columns"]
        require(sorted(a.parent_id.to_list())==sorted(ro[r]["parent_ids"]),"frozen region")
        mat=M[ids];active=known&(np.asarray(mat.sum(0)).ravel()>0)
        K=mat[:,active];lab=ar[active].astype(float)[:,None]
        f=reference(lab,fam[active]);g=reference(lab,fd[active]);h=reference(lab,fdg[active])
        v=np.concatenate([f,g-f,h-g,lab-h],axis=1)
        close(v.sum(1),lab[:,0],"Ar species components")
        w,x,xs,L=design(a,cols,5);ys=b.moments(Ytotal[ids],w)[1]
        alpha=np.divide(Ytotal[ids],Sall[ids],out=np.zeros(len(ids)),where=Sall[ids]>0)
        y=alpha[:,None]*(K@lab)
        components=(alpha[:,None]*(K@v))[:,None,:]
        # Ar allocation common scale is TOTAL richness, not its own SD. Include total as
        # an extra axis, then transform Ar decomposition to total scale per draw.
        Z=np.concatenate([y,alpha[:,None]*(K@v)],axis=1)
        # Dedicated common-scale bootstrap: total = sum of Ar and non-Ar, with Ar subparts.
        parts=np.column_stack([alpha[:,None]*(K@v),Ytotal[ids]-y[:,0]])
        zz,qq=slopes_boot(a,cols,5,Ytotal[ids,None],parts[:,None,:])
        require(zz is not None,"Ar total scale")
        ar_obs=zz[0,1:5].sum();ar_q=qq[:,0,1:5].sum(1)
        close(ar_obs,c["regional"][r]["strategy:Ar"]["F"],"B58C Ar slope replay")
        vobs=np.r_[ar_obs,zz[0,1:5]];vdraw=np.column_stack([ar_q,qq[:,0,1:5]])
        co.append(vobs[None,:]);dr.append(vdraw[:,None,:])
        regional[r]={"cells":len(a),"known_active":int(active.sum()),"Ar_active":int(lab.sum()),"F":vobs.tolist(),
                     "ci95":[quant(vdraw[:,i]) for i in range(5)]}
        # Exact joint family and diet contributions of labelled Ar to total-richness slope.
        sp=np.asarray(K.T@(L*alpha/ys)).ravel();joint[r]={"family":{},"diet":{}}
        for k in tax_f:joint[r]["family"][k]=float(np.sum(sp[(fam[active]==k)]*lab[fam[active]==k,0]))
        for k in diet_g:joint[r]["diet"][k]=float(np.sum(sp[diet[active]==k]*lab[diet[active]==k,0]))
        close(sum(joint[r]["family"].values()),ar_obs,"Ar family joint");close(sum(joint[r]["diet"].values()),ar_obs,"Ar diet joint")
        for key,gg,ref in [("family_diet",fd[active],g),("family_diet_genus",fdg[active],h)]:
            coeff=sp[:,None];ob=np.sum(coeff*(lab-ref),axis=0)
            q,info=permutation(lab,gg,coeff,[b.SEED,b.REGIONS.index(r)],np.sum(coeff*lab,axis=0))
            q-=np.sum(coeff*ref,axis=0);nulls[key].append(q);obs[key].append(ob);details[key][r]=info
    out=pack_regions(co,dr,["Ar"],["total","family","diet_within_family","genus_within_family_diet","species_within_family_diet_genus"],regional)
    out["joint_regional"]=joint
    out["joint_equal_region"]={typ:{k:float(np.mean([v[typ][k] for v in joint.values()])) for k in keys} for typ,keys in [("family",tax_f),("diet",diet_g)]}
    out["nulls"]={}
    for key in nulls:
        q=np.mean(nulls[key],axis=0);o=np.mean(obs[key],axis=0)
        out["nulls"][key]={**null_summary(q,o),"regional":details[key]}
        pd.DataFrame(q,columns=["Ar_residual"]).to_csv(OUT/("Ar_"+key+"_null.csv"),index=False)
    close(out["mean"]["Ar"]["total"]["F"],c["additive"]["strategy:Ar"]["F"],"B58C mean Ar replay")
    return out
def species_contrast(z,k,ar0):
    pp=[i for i in groups(k) if ar0[i].any() and (~ar0[i]).any()]
    if not pp:return {"status":"STOP","mixed_groups":0}
    weight=np.zeros(len(z))
    for i in pp:
        ia=i[ar0[i]];ib=i[~ar0[i]];weight[ia]=1/(len(pp)*len(ia));weight[ib]=-1/(len(pp)*len(ib))
    obs=weight@z
    q,info=permutation(z,k,np.repeat(weight[:,None],z.shape[1],axis=1),[b.SEED,998],obs)
    return {"status":"PASS","mixed_groups":len(pp),"contrast_taxa":sum(map(len,pp)),**null_summary(q,obs),"exchangeability":info}
def trait_arm(tag,axes,grain=5,coverage=.25,do_null=True):
    raw=fine[axes].to_numpy(float);complete=np.isfinite(raw).all(1)&(raw>0).all(1)
    require(int(complete.sum())=={"physical":264,"sensory":105}[tag],"B57 exact complete roster")
    z0=np.full_like(raw,np.nan);z=np.log(raw[complete]);mu=z.mean(0);sd=z.std(0)
    close(mu,src57["scales"][tag]["mean_log"],"B57 mean");close(sd,src57["scales"][tag]["sd_log"],"B57 sd")
    z0[complete]=(z-mu)/sd
    k=complete&known;n=np.asarray(M[:,k].sum(1)).ravel()
    cov=np.divide(n,Sall,out=np.zeros(len(d)),where=Sall>0)
    dd=d.copy();dd["log_known_richness"]=np.log(np.maximum(n,1));dd["known_coverage"]=cov
    dd=dd[(n>=5)&(cov>=coverage)].copy()
    support=b.regime(dd,b.BREADTH,grain);reg=b.support_regions(support)
    info={"candidate_taxa":int(k.sum()),"support":{r:{j:v.get(j) for j in ["status","parents","blocks5","blocks10","reason","condition_number","removed"]} for r,v in support.items()},"admitted_regions":reg}
    co=[];dr=[];regional={};nulls=[];nullobs=[];nullinfo={};gn=[];go=[];gi={}
    ar_coef=[];allactive=np.zeros(len(names),bool)
    index={int(v):i for i,v in enumerate(d.parent_id)}
    for r in reg:
        a=dd[dd.region==r].copy();ids=np.array([index[int(v)] for v in a.parent_id]);mat=M[ids]
        active=k&(np.asarray(mat.sum(0)).ravel()>0);allactive|=active
        K=mat[:,active];N=np.asarray(K.sum(1)).ravel();W=K.multiply(1/N[:,None]).tocsr()
        zz=z0[active];f=reference(zz,fam[active]);g=reference(zz,fd[active]);h=reference(zz,fds[active])
        parts=np.stack([f,g-f,h-g,zz-h],axis=2)
        Y=W@zz;component=np.stack([W@parts[:,:,i] for i in range(4)],axis=2)
        cols=support[r]["columns"];o,q=slopes_boot(a,cols,grain,Y,component)
        if o is None:regional[r]={"status":"STOP","reason":"constant total trait"};continue
        co.append(o);dr.append(q);w,x,xs,L=design(a,cols,grain);ys=b.moments(Y,w)[1]
        sp=np.asarray(W.T@L).ravel()[:,None]/ys[None,:]
        regional[r]={"status":"PASS","cells":len(a),"active_taxa":int(active.sum()),"coverage":float(w@cov[ids]),
                     "slopes":o.tolist(),"ci95":[[quant(q[:,i,j]) for j in range(o.shape[1])] for i in range(o.shape[0])]}
        # Ar allocation on this domain's exact roster/support (conditional denominator still all species).
        ar_y=Ytotal[ids]*np.asarray(K[:,ar[active]].sum(1)).ravel()/Sall[ids]
        # Use H1 environment controls, not trait count/coverage as predictor of total richness.
        ar_design=b.clean(a,b.DES,w)
        if ar_design["status"]=="PASS":
            wt,xx,ss,Lar=design(a,ar_design["columns"],grain);s0=b.moments(Ytotal[ids],wt)[1]
            av=float(Lar@ar_y/s0) if s0>1e-12 else None
            regional[r]["matched_Ar_allocation_F"]=av
        if do_null:
            for gname,group,ref0,vs,os,infos in [("family_diet_stratum",fds[active],h,nulls,nullobs,nullinfo),("family_diet_stratum_genus",fdsg[active],reference(zz,fdsg[active]),gn,go,gi)]:
                obs0=np.sum(sp*(zz-ref0),axis=0)
                q0,ii=permutation(zz,group,sp,[b.SEED,b.REGIONS.index(r),17],np.sum(sp*zz,axis=0))
                q0-=np.sum(sp*ref0,axis=0);vs.append(q0);os.append(obs0);infos[r]=ii
                if gname=="family_diet_stratum":close(obs0,o[:,4],"trait residual null replay")
    info["regions"]=regional
    if not co:return {**info,"status":"SUPPORT_STOP"}
    out=pack_regions(co,dr,axes,["total","family","diet_within_family","stratum_within_family_diet","species_within_family_diet_stratum"],{r:v for r,v in regional.items() if v.get("status")=="PASS"})
    info.update(out);info["status"]="ELIGIBLE" if len(co)>=4 else "REGIONAL_ONLY"
    info["species_Ar_contrast"]=species_contrast(z0[k],fd[k],ar[k]) if do_null else None
    if do_null:
        info["nulls"]={}
        for key,qs,os,ii in [("family_diet_stratum",nulls,nullobs,nullinfo),("family_diet_stratum_genus",gn,go,gi)]:
            if not qs:continue
            v=np.mean(qs,axis=0);o=np.mean(os,axis=0)
            nn=null_summary(v,o);nn["regional"]=ii;nn["p_Bonferroni_domains"]=[None if p is None else min(1,2*p) for p in nn["p_maxT"]]
            info["nulls"][key]=nn
            pd.DataFrame(v,columns=axes).to_csv(OUT/f"{tag}_{key}_null.csv",index=False)
    return info

result={"stage":"B58D exploratory post-B58C","H1_H2_supported":False,"Ar":ar_analysis(),"traits":{}}
for name,axes in [("physical",["AR","WL_N_m2"]),("sensory",["EO","CD"])]:
    result["traits"][name]={"primary":trait_arm(name,axes),"block10":trait_arm(name,axes,10,do_null=False),
                            "coverage50":trait_arm(name,axes,coverage=.5,do_null=False)}
    q=result["traits"][name]["primary"]
    print("B58D_TRAIT",name,dump({k:v for k,v in q.items() if k not in ["omit_region"]}),flush=True)
a=result["Ar"]
print("B58D_AR",dump({k:v for k,v in a.items() if k not in ["joint_regional","omit_region"]}),flush=True)
for name,q in result["traits"].items():
    print("B58D_SENSITIVITY",name,dump({k:{j:v.get(j) for j in ["status","admitted_regions","mean"]} for k,v in q.items()}),flush=True)
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("B58D_DONE",flush=True)
