"""GV14: descriptive aggregation of observed gridded PAVD, not animal use."""
from pathlib import Path
import sys, json, hashlib, zipfile, sqlite3, math
import numpy as np
import pandas as pd

DB_SHA="28e01e4a41abbb4244cefa304a57204d3f98a4d7df4b2a76fe436ebb03151afc"
archive=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
dbpath=out.parent/"gv14_input.sqlite"
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert len(z.namelist())==1 and z.namelist()[0]=="batter_vertical_db_v3.sqlite"
    with z.open(z.namelist()[0]) as src,dbpath.open("wb") as dst:
        h=hashlib.sha256()
        while (b:=src.read(2**20)):
            h.update(b);dst.write(b)
    assert h.hexdigest()==DB_SHA
db=sqlite3.connect(dbpath.resolve().as_uri()+"?mode=ro",uri=True)
assert db.execute("pragma quick_check").fetchone()==("ok",)
assert db.execute("pragma user_version").fetchone()==(3,)
cols=[f"p{i}" for i in range(6)]
allcols=[f"p{i}" for i in range(16)]
assert db.execute("select count(*) from foliage_native").fetchone()==(167361,)
parents=pd.read_sql_query("select parent_id,region from foliage_parent",db)
assert len(parents)==3774 and not parents.parent_id.duplicated().any()
native=pd.read_sql_query("select n.parent_id,n.region,n.row,n.col,"+",".join("n."+x for x in allcols)+" from foliage_native n join foliage_parent p on n.parent_id=p.parent_id and n.region=p.region",db)
assert len(native)>0 and not native.duplicated(["row","col"]).any()
assert np.isfinite(native[allcols]).all().all() and (native[allcols]>=0).all().all()
species=pd.read_sql_query("select taxon_id,species,family,genus from map_species",db)
membership=pd.read_sql_query("select taxon_id,parent_id from map_membership",db)
assert len(species)==1141 and len(membership)==335117
assert not membership.duplicated(["taxon_id","parent_id"]).any()
assert membership.parent_id.isin(parents.parent_id).sum()==165284
strategy=pd.read_sql_query("select species,stratum,plant,vertebrate,invertebrate,no_split from map_strategy",db)
assert len(strategy)==1035 and not strategy.species.duplicated().any()
species=species.merge(strategy,how="left",on="species",validate="one_to_one")
species["strategy"]=None
valid=(species.no_split==1)&species.stratum.isin(["A","Ar","G","S"])&species[["plant","vertebrate","invertebrate"]].notna().all(axis=1)
species.loc[valid,"strategy"]=species.loc[valid,["stratum","plant","vertebrate","invertebrate"]].apply(lambda r:"|".join(str(x) for x in r),axis=1)
db.close()
keys=["parent_id","region"]
groups=native.groupby(keys,sort=True,observed=True)
cnt=groups.size().rename("native_n")
assert len(cnt)<=len(parents)
dbar=groups[cols].mean()
assert cnt.index.equals(dbar.index)
audit={"parent_reference_checks":0,"species_reference_checks":0,"rank_reference_checks":0,"max_error":0.0,"max_jensen_violation":0.0}
def eq(a,b,kind):
    a=np.asarray(a);b=np.asarray(b)
    assert a.shape==b.shape
    err=float(np.max(np.abs(a-b))) if a.size else 0.
    assert err<=1e-10,(kind,err)
    audit[kind]+=a.size
    audit["max_error"]=max(audit["max_error"],err)
qcols=[f"f{i}" for i in range(6)]+[f"c{i}" for i in range(6)]
def metrics(a):
    f=a[qcols[:6]].to_numpy();c=a[qcols[6:]].to_numpy()
    assert (f.sum(axis=1)>0).all() and (c.sum(axis=1)>0).all()
    a=a.copy()
    diff=f-c
    audit["max_jensen_violation"]=max(audit["max_jensen_violation"],max(0.,-float(diff.min())))
    assert (diff>=-1e-12).all()
    a["gap"]=diff.mean(axis=1)
    a["mean_f"]=f.mean(axis=1);a["mean_c"]=c.mean(axis=1)
    a["tv"]=.5*np.abs(f/f.sum(axis=1)[:,None]-c/c.sum(axis=1)[:,None]).sum(axis=1)
    assert ((a.tv>=-1e-12)&(a.tv<=1+1e-12)).all()
    for name,z in [("f",f),("c",c)]:
        a["D_"+name]=z[:,3:5].mean(axis=1)-z[:,:2].mean(axis=1)
        a["best_"+name]=z.argmax(axis=1)
        a["best_margin_"+name]=np.sort(z,axis=1)[:,-1]-np.sort(z,axis=1)[:,-2]
    return a
def summary(a):
    f=a.D_f.to_numpy();c=a.D_c.to_numpy()
    out={"n":len(a)}
    for k in ["gap","tv","mean_f","mean_c","D_f","D_c"]:
        v=a[k].to_numpy()
        out[k]={"mean":float(v.mean()),"median":float(np.median(v)),"q10":float(np.quantile(v,.1)),"q90":float(np.quantile(v,.9))}
    out["gap_band_means"]=(a[qcols[:6]].to_numpy()-a[qcols[6:]].to_numpy()).mean(axis=0).tolist()
    out["opposite_sign_exact"]=int((f*c<0).sum())
    out["material_sign"]={}
    for t in [.01,.02,.05]:
        eligible=(abs(f)>=t)&(abs(c)>=t)
        opp=eligible&(f*c<0)
        out["material_sign"][str(t)]={"eligible":int(eligible.sum()),"opposite":int(opp.sum()),"fraction":float(opp.sum()/eligible.sum()) if eligible.any() else None}
    eligible=(a.best_margin_f>=.02)&(a.best_margin_c>=.02)
    out["best_band"]={"eligible":int(eligible.sum()),"changed":int((eligible&(a.best_f!=a.best_c)).sum())}
    return out
def regions(a):
    return {str(r):summary(g) for r,g in a.groupby("region",sort=True)}
def pair_count(a,verify=False):
    a=a.sort_values("species").reset_index(drop=True)
    i,j=np.triu_indices(len(a),1)
    f=a.D_f.to_numpy();c=a.D_c.to_numpy()
    df=f[i]-f[j];dc=c[i]-c[j]
    fam=a.family.to_numpy();strat=a.strategy.fillna("").to_numpy()
    samef=fam[i]==fam[j];sames=(strat[i]==strat[j])&(strat[i]!="")
    masks={"all":np.ones(len(i),bool),"same_family":samef,"same_strategy":sames,"same_family_strategy":samef&sames}
    out={}
    for k,m in masks.items():
        d={"pairs":int(m.sum()),"exact_opposite":int((m&(df*dc<0)).sum()),"material":{}}
        for t in [.01,.02,.05]:
            valid=m&(abs(df)>=t)&(abs(dc)>=t);opp=valid&(df*dc<0)
            d["material"][str(t)]={"eligible":int(valid.sum()),"opposite":int(opp.sum()),"fraction":float(opp.sum()/valid.sum()) if valid.any() else None}
        out[k]=d
    if verify:
        for k in masks:
            for t in [.01,.02,.05]:
                n=o=0
                for x in range(len(a)):
                    for y in range(x+1,len(a)):
                        u,v=a.iloc[x],a.iloc[y]
                        sf=u.family==v.family
                        ss=pd.notna(u.strategy) and pd.notna(v.strategy) and u.strategy==v.strategy
                        if k=="same_family" and not sf or k=="same_strategy" and not ss or k=="same_family_strategy" and not(sf and ss):continue
                        x1=u.D_f-v.D_f;x2=u.D_c-v.D_c
                        if abs(x1)>=t and abs(x2)>=t:
                            n+=1;o+=int(x1*x2<0)
                eq(np.array([n,o]),np.array([out[k]["material"][str(t)]["eligible"],out[k]["material"][str(t)]["opposite"]]),"rank_reference_checks")
    return out

settings=[("primary",5,8,False,10),("ell1",1,8,False,10),("ell10",10,8,False,10),("native16",5,16,False,10),("native_weight",5,8,True,10),("range20",5,8,False,20)]
result={"source":{"db_sha256":DB_SHA,"zip_sha256":hashlib.file_digest(archive.open("rb"),"sha256").hexdigest(),"native_complete":167361,"admitted_parent":3774,"native_joined":len(native),"joined_parent":len(cnt),"range_taxa":1141,"range_incidence":335117,"admitted_parent_range_incidence":165284,"strategy_taxa":1035},"settings":{}}
all_p=[];all_s=[]
for name,ell,minn,nw,cut in settings:
    fine=native[keys].copy()
    fine[cols]=np.exp(-ell*native[cols].to_numpy())
    f=fine.groupby(keys,sort=True,observed=True)[cols].mean().to_numpy()
    c=np.exp(-ell*dbar.to_numpy())
    a=pd.DataFrame(np.concatenate((f,c),axis=1),index=cnt.index,columns=qcols).join(cnt).reset_index()
    a=metrics(a[a.native_n>=minn].reset_index(drop=True))
    for reg,g in a.groupby("region",sort=True):
        for idx in sorted(set([g.index[0],g.index[-1]])):
            t=a.loc[idx]
            v=native[(native.parent_id==t.parent_id)&(native.region==reg)][cols].to_numpy()
            assert len(v)==t.native_n
            rf=[math.fsum(math.exp(-ell*float(x)) for x in v[:,k])/len(v) for k in range(6)]
            rc=[math.exp(-ell*math.fsum(float(x) for x in v[:,k])/len(v)) for k in range(6)]
            eq(np.r_[rf,rc],t[qcols].to_numpy(dtype=float),"parent_reference_checks")
    m=membership.merge(a[["parent_id","region","native_n"]+qcols],on="parent_id",validate="many_to_one")
    m["weight"]=m.native_n if nw else 1
    for k in qcols:m[k]=m[k]*m.weight
    g=m.groupby(["taxon_id","region"],sort=True)
    s=g[qcols].sum().div(g.weight.sum(),axis=0)
    s["parents"]=g.size();s["native_n"]=g.native_n.sum()
    s=s[s.parents>=cut].reset_index().merge(species[["taxon_id","species","family","genus","strategy"]],on="taxon_id",validate="many_to_one")
    assert len(s)>0
    s=metrics(s)
    for reg,t in s.groupby("region",sort=True):
        sample=t.sort_values("species").iloc[[0,-1]].drop_duplicates("taxon_id")
        for x in sample.itertuples():
            ids=set(membership.loc[membership.taxon_id==x.taxon_id,"parent_id"])
            b=a[(a.region==reg)&a.parent_id.isin(ids)]
            assert len(b)==x.parents
            w=b.native_n.to_numpy() if nw else np.ones(len(b))
            rr=np.array([math.fsum(float(u)*float(v) for u,v in zip(b[k],w))/math.fsum(w) for k in qcols])
            eq(rr,np.array([getattr(x,k) for k in qcols]),"species_reference_checks")
    pairs={}
    for reg,t in s.groupby("region",sort=True):
        pairs[str(reg)]=pair_count(t)
        pair_count(t.sort_values("species").head(20),verify=True)
    result["settings"][name]={"ell":ell,"min_native":minn,"native_weight":nw,"min_range_parents":cut,"parent":summary(a),"parent_by_region":regions(a),"native_rows_included":int(a.native_n.sum()),"species_region":summary(s),"species_by_region":regions(s),"range_taxa":int(s.species.nunique()),"range_incidence":len(m),"family_n":int(s.family.nunique()),"strategy_species":int(s.loc[s.strategy.notna(),"species"].nunique()),"pairs_by_region":pairs}
    all_p.append(a.assign(setting=name));all_s.append(s.assign(setting=name))
result["audit"]=audit
pd.concat(all_p,ignore_index=True).to_csv(out/"parent_profiles.csv.gz",index=False,compression="gzip")
pd.concat(all_s,ignore_index=True).to_csv(out/"species_region_profiles.csv.gz",index=False,compression="gzip")
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
def slim(s):
    return {"parent_n":s["parent"]["n"],"parent_gap":s["parent"]["gap"]["mean"],"parent_tv":s["parent"]["tv"]["mean"],"parent_flip":s["parent"]["material_sign"]["0.02"],"species_n":s["range_taxa"],"species_region_n":s["species_region"]["n"],"species_gap":s["species_region"]["gap"]["mean"],"species_tv":s["species_region"]["tv"]["mean"],"species_flip":s["species_region"]["material_sign"]["0.02"],"pairs_by_region":{r:{k:v["material"]["0.02"] for k,v in t.items()} for r,t in s["pairs_by_region"].items()}}
receipt={"source":result["source"],"audit":audit,"settings":{k:slim(v) for k,v in result["settings"].items()},"primary":result["settings"]["primary"],"result_sha256":hashlib.sha256((out/"result.json").read_bytes()).hexdigest(),"parent_sha256":hashlib.sha256((out/"parent_profiles.csv.gz").read_bytes()).hexdigest(),"species_sha256":hashlib.sha256((out/"species_region_profiles.csv.gz").read_bytes()).hexdigest()}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
print("GV14_RECEIPT="+json.dumps(receipt,separators=(",",":"),allow_nan=False))
