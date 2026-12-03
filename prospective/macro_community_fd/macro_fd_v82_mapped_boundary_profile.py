"""V82: original macro range-boundary prediction; not observed occupancy."""
import io,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.sparse import csr_matrix
import macro_fd_v74_terrain_matched_exposure as h
v=h.v;ck=h.ck;sha=h.sha
OUT=Path("v82_boundary");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"429b724ce2ebcf2516ea545a819b9895dad895a5"}
BIO=["bio1","bio4","bio5","bio6","bio12","bio15"]
MODELS=["N","G","M","H","V"]
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+"\n")
    print("V82_STAGE",R["status"],flush=True)
def load(path,digest):
    b=Path(path).read_bytes();ck(sha(b)==digest,"archive "+path)
    z=zipfile.ZipFile(io.BytesIO(b));ck(z.testzip() is None,"CRC "+path);return z
def edges(c):
    c=c.sort_values(["region","row","col"]).reset_index(drop=True)
    look={(r.region,int(r.row),int(r.col)):i for i,r in c.iterrows()}
    aa=[];bb=[]
    for i,r in c.iterrows():
        x,y=int(r.row),int(r.col)
        for dx,dy in [(0,1),(1,0)]:
            j=look.get((r.region,x+dx,y+dy))
            if j is not None and x//5==(x+dx)//5 and y//5==(y+dy)//5:
                aa.append(i);bb.append(j)
    a,b=np.array(aa,int),np.array(bb,int)
    ck(len(a)>0 and len(set(zip(a,b)))==len(a),"unique adjacent edges")
    return c,a,b
def features(c,a,b,scale):
    rc=c[["row","col"]].to_numpy(float);d=rc[b]-rc[a];mid=(rc[a]+rc[b])/2
    geo=np.column_stack([d,(d[:,:,None]*mid[:,None,:]).reshape(-1,4)])
    mean= BIO+[f"mean{scale}","log1p_RH98","cover","log1p_PAI","lower_PAVD_fraction","climate_area","GEDI_area","mean_log1p_RH98_count","mean_log1p_PAVD_count"]
    x=c[mean].to_numpy(float)
    L=c[["local_"+k for k in BIO]].to_numpy(float)
    ck(np.isfinite(L).all() and (L>=0).all() and (c[f"sd{scale}"]>=0).all(),"local moments")
    fine=np.column_stack([np.log1p(np.sqrt(L)),np.log1p(c[f"sd{scale}"].to_numpy())])
    eta=c.eta.to_numpy(float)
    X=np.column_stack([geo,x[b]-x[a],fine[b]-fine[a],eta[b]-eta[a]])
    ck(np.isfinite(X).all() and (eta>=0).all() and (eta<=1+1e-10).all(),"finite structural features")
    return X,{"G":6,"M":6+len(mean),"H":6+len(mean)+7,"V":X.shape[1]}
def build(c,old,names,M,shape,scale,tag):
    c,a,b=edges(c);X,dim=features(c,a,b,scale)
    ids=np.ravel_multi_index(c[["row","col"]].to_numpy(int).T,shape);idx={n:i for i,n in enumerate(names)}
    rc=c[["row","col"]].to_numpy(int);reg=c.region.to_numpy();e_reg=reg[a]
    block5=np.array([f"{r}:{i//5}:{j//5}" for r,(i,j) in zip(e_reg,rc[a])]);block10=np.array([f"{r}:{i//10}:{j//10}" for r,(i,j) in zip(e_reg,rc[a])])
    rows=[];support=[]
    for s in old.itertuples(index=False):
        ck(s.species in idx,"range roster")
        m=M[idx[s.species],ids];celln=int(m[reg==s.region].sum())
        if tag=="full10":ck(celln==s.supported_cells,"V72 support replay")
        ee=np.flatnonzero((e_reg==s.region)&(m[a]!=m[b]))
        n5=len(set(block5[ee]));n10=len(set(block10[ee]))
        good=len(ee)>=5 and n5>=3 and n10>=2
        support.append(dict(region=s.region,species=s.species,family=s.family,genus=s.genus,band=s.band,cells=celln,edges=len(ee),blocks5=n5,blocks10=n10,support=good))
        if good:
            rows.append(pd.DataFrame(dict(region=s.region,species=s.species,family=s.family,genus=s.genus,band=s.band,edge=ee,block5=block5[ee],block10=block10[ee],y=m[b[ee]].astype(float))))
    d=pd.concat(rows,ignore_index=True) if rows else pd.DataFrame()
    return d,X,dim,pd.DataFrame(support),len(a)
def weights(d,block):
    w=np.ones(len(d));parent=[]
    for k in ["region","family","genus","species",block]:
        w/=d.groupby(parent,sort=False)[k].transform("nunique").to_numpy() if parent else d[k].nunique()
        parent.append(k)
    w/=d.groupby(parent,sort=False).y.transform("size").to_numpy()
    ck(abs(w.sum()-1)<1e-10 and (w>0).all(),"hierarchy weights");return w
def fmap(vals):
    return {k:i%5 for i,k in enumerate(sorted(set(vals),key=lambda s:(sha(str(s).encode()),str(s))))}
def folds(d,block,scheme):
    bm={}
    for reg,g in d.groupby("region"):bm.update(fmap(g[block]))
    gm=fmap(d.genus);bf=d[block].map(bm).to_numpy();gf=d.genus.map(gm).to_numpy()
    cases=[];omitted=[];use=np.zeros(len(d),bool)
    for k in range(5):
        for j in ([None] if scheme=="spatial" else range(5)):
            tr=bf!=k;te=bf==k
            if j is not None:tr&=gf!=j;te&=gf==j
            if not te.any():continue
            a=d.loc[tr];b=d.loc[te]
            info=dict(block_fold=k,genus_fold=j,train_species_regions=len(a[["region","species"]].drop_duplicates()),train_genera=a.genus.nunique(),train_regions=a.region.nunique(),train_blocks=a[block].nunique(),test_edges=len(b),test_blocks=b[block].nunique())
            gate=info["train_species_regions"]>=20 and info["train_genera"]>=10 and info["train_regions"]>=3 and info["train_blocks"]>=10 and info["test_edges"]>=20 and info["test_blocks"]>=2
            if gate:
                ck(not set(a[block])&set(b[block]) and (j is None or not set(a.genus)&set(b.genus)),"holdout leakage")
                ck(not (use&te).any(),"test overlap");use|=te;cases.append((k,j,tr,te))
            else:omitted.append(info)
    w=weights(d,block)
    support=[]
    for r,g in d.groupby("region"):
        m=d.region.eq(r).to_numpy();cv=float(w[m&use].sum()/w[m].sum());nb=d.loc[m&use,block].nunique()
        support.append(dict(region=r,coverage=cv,test_blocks=nb,passed=bool(cv>=.8-1e-12 and nb>=(10 if block=="block5" else 5))))
    return cases,use,dict(admitted_folds=len(cases),omitted=omitted,regions=support,passed=all(x["passed"] for x in support))
def sparse_design(X,f,s,nf,ns,fw,sw):
    n,p=X.shape;rr=np.arange(n);a=np.arange(p);mat=[];row=[];col=[]
    for group,count,offset,mass in [(np.zeros(n,int),1,0,np.ones(1)),(f,nf,p,fw),(s,ns,p*(1+nf),sw)]:
        use=group>=0
        if use.any():
            values=X[use]/np.sqrt(mass[group[use]])[:,None]
            mat.append(values.ravel());row.append(np.repeat(rr[use],p));col.append((offset+group[use,None]*p+a[None,:]).ravel())
    z=csr_matrix((np.concatenate(mat),(np.concatenate(row),np.concatenate(col))),shape=(n,p*(1+nf+ns)))
    z.eliminate_zeros();return z
def fit(d,X,tr,te,block,p):
    a=d.loc[tr];b=d.loc[te];w=weights(a,block);y=a.y.to_numpy()
    x=X[a.edge.to_numpy(),:p];xx=X[b.edge.to_numpy(),:p]
    sd=np.sqrt(w@(x*x));sd=np.where(sd>1e-12,sd,1.);x=x/sd;xx=xx/sd
    fam=sorted(a.family.unique());sp=sorted(a.species.unique());fm={k:i for i,k in enumerate(fam)};sm={k:i for i,k in enumerate(sp)}
    f=a.family.map(fm).to_numpy(int);s=a.species.map(sm).to_numpy(int)
    ft=b.family.map(fm).fillna(-1).to_numpy(int);st=b.species.map(sm).fillna(-1).to_numpy(int)
    fw=np.bincount(f,weights=w,minlength=len(fam));sw=np.bincount(s,weights=w,minlength=len(sp))
    Z=sparse_design(x,f,s,len(fam),len(sp),fw,sw);T=sparse_design(xx,ft,st,len(fam),len(sp),fw,sw)
    # Parameter scaling by square root of training marginal weight implements exactly the frozen penalty.
    def objective(beta):
        u=Z@beta;loss=float(w@(np.logaddexp(0,u)-y*u)+.05*(beta@beta));grad=Z.T@(w*(expit(u)-y))+.1*beta
        return loss,grad
    r=minimize(objective,np.zeros(Z.shape[1]),jac=True,method="L-BFGS-B",options={"gtol":1e-9,"ftol":1e-13,"maxiter":500,"maxls":30})
    val,grad=objective(r.x);g=float(np.max(abs(grad)));ck(np.isfinite(r.x).all() and g<=1e-6,"ridge gradient")
    u=T@r.x;ck(np.isfinite(u).all(),"finite held logits")
    # Exact directional swap invariance, no intercept.
    ck(np.max(abs(expit(u)+expit(-u)-1))<1e-12,"swap invariance")
    return u,g
def evaluate(d,X,dim,block,scheme,cases,use):
    pred=np.full((len(d),len(MODELS)),np.nan);diag=[]
    for k,j,tr,te in cases:
        pred[te,0]=0.
        for m,name in enumerate(MODELS[1:],1):
            pred[te,m],grad=fit(d,X,tr,te,block,dim[name]);diag.append(grad)
    ck(np.array_equal(np.isfinite(pred).all(1),use),"fixed common rows")
    z=d.loc[use].copy();w=weights(z,block);y=z.y.to_numpy();u=pred[use];loss=y[:,None]*u-np.logaddexp(0,u)
    ck(np.isfinite(loss).all(),"finite log scores")
    for i,k in enumerate(MODELS):z[k]=w*loss[:,i]
    z["weight"]=w
    blocktab=z.groupby(["region",block],as_index=False)[["weight"]+MODELS].sum();scores={k:float(z[k].sum()) for k in MODELS}
    ck(abs(scores["N"]+np.log(2))<1e-12 and abs(blocktab.weight.sum()-1)<1e-12,"score identity")
    contrasts={}
    rng=np.random.default_rng(20261203)
    for p,q in [("V","H"),("H","M"),("M","G"),("G","N"),("V","N")]:
        name=p+"_"+q
        regs={};draws=[]
        for r,g in blocktab.groupby("region"):
            gain=(g[p]-g[q]).to_numpy();ww=g.weight.to_numpy();regs[r]=float(gain.sum()/ww.sum())
            nb=len(g);draw=rng.multinomial(nb,np.full(nb,1/nb),size=1999);draws.append((draw@gain)/(draw@ww))
        val=scores[p]-scores[q];ck(abs(val-np.mean(list(regs.values())))<1e-12,"region equal score")
        omit={r:float(np.mean([x for k,x in regs.items() if k!=r])) for r in regs}
        ci=np.quantile(np.mean(draws,axis=0),[.025,.975]).tolist()
        contrasts[name]=dict(mean=val,regions=regs,omit_region=omit,interval=ci)
    return dict(rows=len(z),scores=scores,contrasts=contrasts,max_gradient=max(diag),blocks=len(blocktab)),blocktab
def toy():
    d=pd.DataFrame(dict(region=["a","a","a","b"],family=["f"]*4,genus=["g"]*4,species=["s"]*4,block5=["a:1","a:1","a:2","b:1"],y=[0.,1.,1.,0.]))
    ck(np.allclose(weights(d,"block5"),[.125,.125,.25,.5]),"toy hierarchy")
    x=np.array([[1.,2.],[-3.,4.],[0.,1.]])
    z=sparse_design(x,np.array([0,1,-1]),np.array([0,-1,1]),2,2,np.array([.2,.8]),np.array([.4,.6]))
    ck(np.max(abs(z.toarray()[0,:2]-x[0]))<1e-12 and np.max(abs(z.toarray()[2,2:6]))<1e-12,"toy sparse design")
def main():
    toy()
    with load("v78.zip","0ea10c6f995336a24b3235c633858fabd42dc2a7dac4a6305c299dbc4b5a1dcd") as z:
        full=h.read(z,"full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95")
        common=h.read(z,"common_cell_climate.csv","71ceaa59b9aa182cdcf96bf7f2f7f328a42da2942f241e017e092f76028a5cdd")
    with load("v72.zip","ff880d4e6426109384efc78e7c9c6af06129682f164347fce2039429f691ece0") as z:
        old=h.read(z,"exposure.csv","63cfbf197901e11cdba45bdec21a02c5bc1e1493172506598536ba4a82f92835")
    old=old[old.design=="cell"].copy();ck(len(old)==668 and old.species.nunique()==581 and not old.duplicated(["region","species"]).any(),"original roster")
    ck(len(full)==2487 and len(common)==2477,"environment frame")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"range maps")
    ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","map metadata")
    R["status"]="SUPPORT";save();frames={}
    for tag,c,scale in [("full10",full,10),("common5",common,5),("common10",common,10)]:
        frames[tag]=build(c,old,names,M,shape,scale,tag)
    s={tag:set(map(tuple,t.loc[t.support,["region","species"]].to_numpy())) for tag,(_,_,_,t,_) in frames.items()}
    ck(s["common5"]==s["common10"],"common support")
    allowed=set.intersection(*s.values());R["common_species_regions"]=len(allowed);R["support"]={}
    for tag,(d,X,dim,t,n) in frames.items():
        t["admitted"]=[(r,s) in allowed for r,s in zip(t.region,t.species)];t.to_csv(OUT/f"{tag}_support.csv",index=False)
        if len(d):d=d[np.array([(r,s) in allowed for r,s in zip(d.region,d.species)])].reset_index(drop=True)
        reg=[]
        for r in sorted(full.region.unique()):
            a=t[(t.region==r)&t.admitted];b=d[d.region==r] if len(d) else pd.DataFrame()
            n5=b.block5.nunique() if len(b) else 0;n10=b.block10.nunique() if len(b) else 0
            reg.append(dict(region=r,species_regions=len(a),families=a.family.nunique(),edge_labels=len(b),blocks5=n5,blocks10=n10,pass_gate=bool(len(a)>=20 and a.family.nunique()>=5 and n5>=10 and n10>=5)))
        R["support"][tag]=dict(candidate_edges=n,regions=reg,pass_gate=all(x["pass_gate"] for x in reg))
        frames[tag]=(d,X,dim,t,n)
    save()
    if not all(a["pass_gate"] for a in R["support"].values()):
        R["status"]="SUPPORT_STOP";save();return
    plans={};R["validation_support"]={}
    for tag,(d,X,dim,t,n) in frames.items():
        for block in ["block5","block10"]:
            for scheme in ["spatial","genus_spatial"]:
                key=f"{tag}_{block}_{scheme}";cases,use,info=folds(d,block,scheme);plans[key]=(cases,use);R["validation_support"][key]=info
    save()
    if not all(a["passed"] for a in R["validation_support"].values()):
        R["status"]="VALIDATION_SUPPORT_STOP";save();return
    R["status"]="FIT";save();results={}
    for tag,(d,X,dim,t,n) in frames.items():
        for block in ["block5","block10"]:
            for scheme in ["spatial","genus_spatial"]:
                key=f"{tag}_{block}_{scheme}";cases,use=plans[key]
                results[key],tab=evaluate(d,X,dim,block,scheme,cases,use)
                tab.to_csv(OUT/f"{key}_scores.csv",index=False);R["results"]=results;save()
    primary=[a for k,a in results.items() if k.startswith("full10")]
    R["structure_screen"]=bool(all(a["contrasts"]["V_H"]["mean"]>0 and a["contrasts"]["V_N"]["mean"]>0 and sum(x>0 for x in a["contrasts"]["V_H"]["regions"].values())>=3 and min(a["contrasts"]["V_H"]["omit_region"].values())>0 and a["contrasts"]["V_H"]["interval"][0]>0 for a in primary) and all(a["contrasts"]["V_H"]["mean"]>0 for a in results.values()))
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
