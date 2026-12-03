"""V90 fixed native/coarsened map comparison on GBIF recorded-label assignments."""
import io,json,hashlib,zipfile,math
from pathlib import Path
import numpy as np,pandas as pd
import macro_fd_v89_recorded_affinity as v
OUT=Path("v90_map_resolution");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"e99d3a70ea5027a5b448d72c82275bb11fc26f58","scope":"coverage and conditional recorded-label discrimination; not occupancy or independently mapped provenance"}
SET=[(g,n,s) for g in ["guard24","guard12"] for n in [8,16] for s in [0,4]]
MET=["fine_D","coarse_D","fine_own","fine_swap","coarse_own","coarse_swap","delta_D","delta_own","delta_swap"]
ck=v.ck;sha=v.sha
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n");print("V90_STAGE",R["status"],flush=True)
def old():
    b=Path("v89.zip").read_bytes();ck(sha(b)=="c6aa848a154557f5ef9479f8d9949668b17fcb2572662fe57aecddc0a2df4de7","V89 archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        ck(z.testzip() is None,"V89 CRC");b=z.read("receipt.json");ck(sha(b)=="965385f363c51a9db01b341a18c2faca7a678fbeb9db7571e8c7c70430a54756","V89 receipt")
        return json.loads(b)
def maps(M,A):
    r=A["row"].astype(int);c=A["col"].astype(int);reg=A["region"];n=len(r);out={};errors=0;counts={}
    for g,k,s in SET:
        fine=M[g];C=np.full((160,n),-1,np.int8)
        for region in np.unique(reg):
            ix=np.flatnonzero(reg==region);t=((r[ix]+s)//k)*10000+(c[ix]+s)//k;_,j=np.unique(t,return_inverse=True)
            nt=int(j.max()+1)
            for tax in range(160):
                f=fine[tax,ix];kn=np.bincount(j,weights=(f!=0),minlength=nt);pos=np.bincount(j,weights=(f==1),minlength=nt)
                good=(f!=0)&(kn[j]>=8);C[tax,ix[good]]=(pos[j[good]]>0).astype(np.int8)
                ck(not ((C[tax,ix]==0)&(f==1)).any(),"coarse superset")
                errors+=int(good.sum())
        out[(g,k,s)]=C
        counts[f"{g}_{k}_{s}"]={"known":int((C>=0).sum()),"positive":int((C==1).sum())}
    valid=np.logical_and.reduce([c>=0 for c in out.values()])
    R["map_filling"]={"known_by_setting":counts,"superset_checks":errors,"common_known":int(valid.sum())}
    return out,valid
def broad(regs):return len(regs)>=4 and len(set(regs)&v.MAINREG)>=2
def weights(d,levels):
    w=np.ones(len(d));p=[]
    for x in levels:
        w/=d.groupby(p,sort=False)[x].transform("nunique").to_numpy() if p else d[x].nunique();p.append(x)
    w/=d.groupby(p,sort=False).region.transform("size").to_numpy();ck(abs(w.sum()-1)<1e-10,"weight hierarchy");return w
def coverage(d,M,C,valid):
    d=d.copy();i=d.taxon.to_numpy();j=d.cell.to_numpy();ok=valid[i,j]
    support={};regs=[]
    for r,a in d.groupby("region"):
        b=a.loc[ok[a.index.to_numpy()]];n=len(b);cells=b.cell.nunique();ds=b.source.nunique();bl=b.block40.nunique();gate=n>=50 and cells>=10 and ds>=3 and bl>=3
        support[r]={"labels":len(a),"admitted_labels":n,"cells":cells,"datasets":ds,"blocks480":bl,"passed":bool(gate)}
        if gate:regs.append(r)
    z=d[ok&d.region.isin(regs)].copy();res={}
    if len(z):
        w=weights(z,["region","source","year","cell"]);i=z.taxon.to_numpy();j=z.cell.to_numpy()
        for g,n,s in SET:
            fine=(M[g][i,j]==1).astype(float);coarse=C[g,n,s][i,j].astype(float)
            ck((coarse>=fine).all(),"coverage superset")
            res[f"{g}_{n}_{s}"]={"fine":float(w@fine),"coarse":float(w@coarse),"delta":float(w@(coarse-fine)),"regions":{r:{"fine":float(w[m]@fine[m]/w[m].sum()),"coarse":float(w[m]@coarse[m]/w[m].sum())} for r in regs for m in [z.region.eq(r).to_numpy()]}}
    return {"support":support,"admitted_regions":regs,"broad":broad(regs),"results":res}
def candidates(d,valid):
    info={};rows=[]
    for (region,src,y,bl),g in d.groupby(["region","source","year","block40"],sort=True):
        dic={tuple(k):(int(a.cell.iloc[0]),np.sort(a.taxon.unique())) for k,a in g.groupby(["row","col"],sort=True)}
        q=info.setdefault(region,{"geographic_candidates":0,"distinct_label_candidates":0,"candidate_dyads":0,"eligible_pairs":0,"eligible_dyads":0,"swapped_also_recorded":0})
        for (r,c),(a,ta) in dic.items():
            for dr,dc in v.OFFSETS:
                hit=dic.get((r+dr,c+dc))
                if hit is None:continue
                b,tb=hit;q["geographic_candidates"]+=1
                i=np.repeat(ta,len(tb));j=np.tile(tb,len(ta));k=i!=j;i=i[k];j=j[k];q["candidate_dyads"]+=len(i)
                if not len(i):continue
                q["distinct_label_candidates"]+=1
                k=valid[i,a]&valid[i,b]&valid[j,a]&valid[j,b]
                i=i[k];j=j[k]
                if not len(i):continue
                q["eligible_pairs"]+=1;q["eligible_dyads"]+=len(i);q["swapped_also_recorded"]+=int((np.isin(i,tb)&np.isin(j,ta)).sum())
                rows.append((region,src,int(y),r,c,dr,dc,a,b,i,j))
    return rows,info
def supports(rows):
    ans={}
    for region in v.R["maps"]["regions"]:
        rr=[x for x in rows if x[0]==region];taxa=set();cells=set();src=set();b40=set();b80=set()
        for r,s,y,a,b,dr,dc,i,j,k,l in rr:
            src.add(s);b40.add((a//40,b//40));b80.add((a//80,b//80));cells.update([i,j]);taxa.update(k.tolist());taxa.update(l.tolist())
        q={"pairs":len(rr),"dyads":sum(len(x[-1]) for x in rr),"blocks480":len(b40),"blocks960":len(b80),"datasets":len(src),"taxa":len(taxa),"cells":len(cells)}
        q["passed"]=bool(q["pairs"]>=100 and q["blocks480"]>=10 and q["blocks960"]>=5 and q["datasets"]>=5 and q["taxa"]>=10)
        ans[region]=q
    regs=[r for r,q in ans.items() if q["passed"]];return {"regions":ans,"admitted_regions":regs,"broad":broad(regs)}
def score_map(K,a,b,i,j,kind):
    if kind=="fine":
        f=lambda x:(x==1).astype(int)
    else:
        f=lambda x:x.astype(int)
    own=(f(K[i,a])+f(K[j,b]))/2;swap=(f(K[i,b])+f(K[j,a]))/2
    return .5+.5*np.sign(own-swap),own,swap
def evaluate(rows,sup,M,C):
    result=[];checks=0;maxerr=0.
    for region,src,y,r,c,dr,dc,a,b,i,j in rows:
        if region not in sup["admitted_regions"]:continue
        for g,k,s in SET:
            fd,fo,fs=score_map(M[g],a,b,i,j,"fine");cd,co,cs=score_map(C[g,k,s],a,b,i,j,"coarse")
            ck((co>=fo).all() and (cs>=fs).all(),"map fill own/swap monotonic")
            same=(r+s)//k==(r+dr+s)//k and (c+s)//k==(c+dc+s)//k
            if same:ck(np.all(cd==.5),"coarse same-tile ties")
            if checks<3000:
                for h in range(min(3,len(i))):
                    for K,D,O,S0 in [(M[g],fd,fo,fs),(C[g,k,s],cd,co,cs)]:
                        own=(int(K[i[h],a]==1)+int(K[j[h],b]==1))/2
                        swap=(int(K[i[h],b]==1)+int(K[j[h],a]==1))/2
                        z=1. if own>swap else 0. if own<swap else .5
                        err=max(abs(z-D[h]),abs(own-O[h]),abs(swap-S0[h]));ck(err<1e-12,"literal dyad");maxerr=max(maxerr,err);checks+=1
            result.append((region,src,y,r//40,c//40,g,k,s,same,len(i),float(fd.mean()),float(cd.mean()),float(fo.mean()),float(fs.mean()),float(co.mean()),float(cs.mean()),float((fd-cd).mean()),float((co-fo).mean()),float((cs-fs).mean())))
    R.setdefault("audit",[]).append({"literal_dyad_checks":checks,"max_error":maxerr})
    return pd.DataFrame(result,columns=["region","source","year","br","bc","guard","tile","shift","same_tile","dyads"]+MET)
def blocktab(d,grain):
    a=d.groupby(["region","source","year","br","bc"],as_index=False).agg({**{k:"mean" for k in MET},"dyads":"sum"});a["pairs"]=d.groupby(["region","source","year","br","bc"],sort=True).size().to_numpy()
    if grain==80:
        a["br"]//=2;a["bc"]//=2;a=a.groupby(["region","source","year","br","bc"],as_index=False).agg({**{k:"mean" for k in MET},"dyads":"sum","pairs":"sum"})
    a["block"]=a.br.astype(str)+":"+a.bc.astype(str);a["weight"]=weights(a,["region","source","year","block"])
    return a
def summarize(d,grain):
    a=blocktab(d,grain);w=a.weight.to_numpy();means={k:float(w@a[k]) for k in MET};regs={}
    for r,g in a.groupby("region"):
        regs[r]={k:float(np.average(g[k],weights=g.weight)) for k in MET}
    ck(abs(means["fine_D"]-means["coarse_D"]-means["delta_D"])<1e-12,"discrimination identity")
    rng=np.random.default_rng(20261203);boot=np.zeros((1999,len(MET)))
    for _,g in a.groupby(["region","source","year"],sort=True):
        n=len(g);draw=rng.multinomial(n,np.full(n,1/n),size=1999);boot+=draw@g[MET].to_numpy()/n*g.weight.sum()
    omit={r:float(np.mean([z["delta_D"] for s,z in regs.items() if s!=r])) for r in regs} if len(regs)>1 else {}
    counts=d.source.value_counts();largest=counts.index[0];sub=d[d.source!=largest];leave=None
    if len(sub) and sub.region.nunique()==d.region.nunique():
        b=blocktab(sub,grain);leave=float(b.weight@b.delta_D)
    rec={"pairs":len(d),"dyads":int(d.dyads.sum()),"mean":means,"regions":regs,"interval":dict(zip(MET,np.quantile(boot,[.025,.975],axis=0).T.tolist())),"omit_region":omit,"largest_dataset_pair_share":float(counts.iloc[0]/len(d)),"omit_largest_dataset_delta_D":leave}
    a["block"]=a.apply(lambda x:sha(f"{x.region}:{x.br}:{x.bc}:{grain}".encode())[:20],axis=1);a=a.drop(columns=["br","bc"])
    return rec,a
def gate(sup,results):
    if not sup["broad"]:return False
    for grain in [40,80]:
        a=results[f"guard24_8_0_{grain}"]
        if not(a["mean"]["delta_D"]>0 and a["interval"]["delta_D"][0]>0 and a["mean"]["fine_D"]>.5 and sum(z["delta_D"]>0 for z in a["regions"].values())>=math.ceil(.75*len(a["regions"])) and min(a["omit_region"].values())>0):return False
    return all(x["mean"]["delta_D"]>0 for x in results.values())
def main():
    prior=old();ck(prior["status"]=="BROAD_SUPPORT_STOP","prior status")
    v.OUT=OUT/"source_replay";v.OUT.mkdir(exist_ok=True);M,A,fam=v.load();R["status"]="SOURCE_REPLAY";save();d=v.extract(M,A)
    ck(v.R["record_attrition"]==prior["record_attrition"] and v.R["records_by_region"]==prior["records_by_region"] and v.R["maps"]==prior["maps"],"V89 source counts")
    R["source_replayed"]=True;R["record_attrition"]=v.R["record_attrition"];R["records_by_region"]=v.R["records_by_region"]
    lookup=np.full(tuple(A["shape"]),-1,np.int32);lookup[A["row"],A["col"]]=np.arange(len(A["row"]));d["cell"]=lookup[d.row.to_numpy(),d.col.to_numpy()];ck((d.cell>=0).all(),"source cell join");d["block40"]=(d.row//40).astype(str)+":"+(d.col//40).astype(str)
    R["status"]="MAPS";save();C,valid=maps(M,A);R["status"]="SUPPORT";save();R["eras"]={};tables=[]
    for era,raw in [("historical_2000_2023",d),("contemporary",d[d.contemporary])]:
        obs=raw.drop_duplicates(["region","source","year","cell","taxon"]).reset_index(drop=True);ck(len(obs)==prior["eras"][era]["recorded_label_rows"],"V89 label roster count")
        rows,attr=candidates(obs,valid);sup=supports(rows);q={"recorded_label_rows":len(obs),"assignment_attrition":attr,"assignment_support":sup,"coverage":coverage(obs,M,C,valid),"results":{}}
        R["eras"][era]=q;save()
        z=evaluate(rows,sup,M,C)
        if len(z):
            for (g,n,s),x in z.groupby(["guard","tile","shift"],sort=True):
                for grain in [40,80]:
                    name=f"{g}_{n}_{s}_{grain}";q["results"][name],a=summarize(x,grain);a.insert(0,"setting",name);a.insert(0,"era",era);tables.append(a)
            p=z[(z.guard=="guard24")&(z.tile==8)&(z["shift"]==0)]
            q["within_tile_descriptive"]={str(k):summarize(x,40)[0] for k,x in p.groupby("same_tile") if len(x)}
        q["screen"]=gate(sup,q["results"]);save();del rows,z
    if tables:pd.concat(tables,ignore_index=True).to_csv(OUT/"aggregate_block_scores.csv",index=False)
    a=R["eras"]["historical_2000_2023"];b=R["eras"]["contemporary"];R["historical_discrimination_screen"]=a["screen"];R["contemporary_sign_supported"]=bool(b["assignment_support"]["broad"] and all(x["mean"]["delta_D"]>0 for x in b["results"].values()))
    R["status"]="COMPLETE" if a["assignment_support"]["broad"] else "BROAD_SUPPORT_STOP";save()
if __name__=="__main__":
    try:main()
    except Exception as e:R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,ValueError) else None);save();raise
