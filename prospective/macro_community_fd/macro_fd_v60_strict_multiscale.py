"""V60: fixed original provider and geography fold intersections on prior GVSM supports."""
import hashlib,io,json,math,os,sys,zipfile
from pathlib import Path
import numpy as np
import requests

PIN="7e84083976a04e2a93fd99de00a7591c527aa3ea"
REF=Path("scale_reference/prospective/macro_community_fd/european_response_partition").resolve()
sys.path.insert(0,str(REF))
from scale_context import run as core

OUT=Path("v60_strict_multiscale.json")
RUNGS=((1,2,5,10,25,50),(1,2,5,10,25),(1,2,5,10))
EXPECT=(6970,12245,25410)
BLOCKS=(39,45,46)
CONTRASTS=("R1-B","R1-R5","R1-R10")
AID=15574633908
SHA="037062835225029201209b9992318df80fc6aaffa80d10eeaf56cc38aa170d9e"
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V60_STAGE="+o["status"],flush=True)
def artifact(o):
    url=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{AID}/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status();buf=bytearray()
        for b in r.iter_content(65536):
            buf.extend(b);assert len(buf)<=5*1024**2
    assert hashlib.sha256(buf).hexdigest()==SHA
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        assert z.testzip() is None and sum(x.file_size for x in z.infolist())<10*1024**2
        f=[x for x in z.infolist() if Path(x.filename).name=="scale_context_result.json"];assert len(f)==1
        raw=z.read(f[0])
    o["reference_artifact"]={"id":AID,"sha256":SHA,"member_sha256":hashlib.sha256(raw).hexdigest(),"crc_verified":True}
    return json.loads(raw)
def taxa(m,q):return set(np.r_[m.sa[q],m.sb[q]])
def census(m,pair):
    splits=[];omitted=[];used=np.zeros(len(pair),bool)
    for k in range(5):
        for h in range(5):
            tr=pair&(m.spacefold!=k)&(m.sourcefold!=h);te=pair&(m.spacefold==k)&(m.sourcefold==h)
            assert not np.any(tr&te)
            assert not(set(m.block[tr])&set(m.block[te])) and not(set(m.provider[tr])&set(m.provider[te]))
            row={"fold":f"block{k+1}_source{h+1}","k":k,"h":h,
                 "train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),
                 "train_blocks":len(set(m.block[tr])),"test_blocks":len(set(m.block[te])),
                 "train_providers":len(set(m.provider[tr])),"test_providers":len(set(m.provider[te])),
                 "train_taxa":len(taxa(m,tr)),"test_taxa":len(taxa(m,te)),
                 "untrained_test_taxa":len(taxa(m,te)-taxa(m,tr))}
            reasons=[name for name,ok in (("train_pairs",row["train_pairs"]>=300),("test_pairs",row["test_pairs"]>=10),("train_blocks",row["train_blocks"]>=10),("test_blocks",row["test_blocks"]>=3),("taxa",row["untrained_test_taxa"]==0)) if not ok]
            row["admitted"]=not reasons;row["reasons"]=reasons
            if reasons:omitted.append(row);continue
            assert not np.any(used&te)
            used|=te;splits.append((tr,te,row))
    coverage=float(used.sum()/pair.sum())
    b=len(set(m.block[used]));p=len(set(m.provider[used]));s=len(taxa(m,used))
    gates={"intersections":len(splits)>=12,"test_blocks":b>=20,"test_providers":p>=10,"test_taxa":s>=10,"coverage":coverage>=.8}
    return splits,used,{"admitted":all(gates.values()),"gates":gates,"intersections":len(splits),
            "all_intersections":25,"test_pairs":int(used.sum()),"common_pairs":int(pair.sum()),
            "coverage":coverage,"blocks":b,"providers":p,"taxa":s,
            "admitted_splits":[row for tr,te,row in splits],"omitted_splits":omitted}
def fit_all(m,arrays,levels,base,tr,te):
    w=m.weights(("mask",None,tr))
    result=[];diag=[]
    for grain in (None,*levels):
        X=core.design(m,base,tr,te,None if grain is None else arrays[grain][0])
        v,d=core.fit_predict(X,tr,te,w)
        result.append(v);diag.append(d)
    return np.column_stack(result),diag
def summarize(m,scores,used,names,splits):
    assert used.any() and np.isfinite(scores[used]).all()
    w=m.weights(("mask",None,used));ids=np.unique(m.block[used])
    bw=np.bincount(m.block[used],weights=w[used],minlength=m.block.max()+1)
    blocks=[]
    for b in ids:
        q=used&(m.block==b)
        blocks.append((w[q]/bw[b])@scores[q])
    mat=np.stack(blocks)
    assert np.allclose(mat.mean(0),w[used]@scores[used],atol=1e-12)
    rng=np.random.default_rng(20261202)
    draws=rng.integers(0,len(ids),size=(9999,len(ids)))
    folds=[]
    for tr,te,row in splits:
        q=used&te
        assert q.any()
        wt=m.weights(("mask",None,q))
        folds.append({"fold":row["fold"],"pairs":int(q.sum()),"scores":dict(zip(names,(wt[q]@scores[q]).tolist()))})
    result={}
    for a,b in [(n,"B") for n in names[1:]]+[("R1",n) for n in names[2:]]:
        d=mat[:,names.index(a)]-mat[:,names.index(b)]
        om=(d.sum()-d)/(len(d)-1)
        fg=np.array([f["scores"][a]-f["scores"][b] for f in folds])
        result[a+"-"+b]={"gain":float(d.mean()),"positive_blocks":int((d>0).sum()),"blocks":len(d),
                "positive_intersections":int((fg>0).sum()),"intersections":len(fg),
                "omit_block_range":[float(om.min()),float(om.max())],
                "conditional_block_bootstrap95":np.quantile(d[draws].mean(1),[.025,.975]).tolist(),
                "intersection_gains":fg.tolist(),
                "screen":bool(d.mean()>0 and (fg>0).sum()>=math.ceil(.8*len(fg)) and om.min()>0)}
    return {"scores":dict(zip(names,mat.mean(0).tolist())),"contrasts":result,"splits":folds,
            "joint_pass":all(result[k]["screen"] for k in CONTRASTS)}
def main():
    o={"status":"START","scope":"post-result GVSM profile-grain transfer diagnostic; no independent SDM","reference_commit":PIN,"series":{}}
    save(o)
    try:
        prior=artifact(o);assert prior["status"]=="COMPLETE"
        ledger_path=REF/"scale_context/SCORE_LEDGER.json"
        raw=ledger_path.read_bytes()
        assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="f423375f576f810e1c888be706362808bec591bd"
        ledger=json.loads(raw)
        m=core.EuropeanModel();assert m.n==14 and len(m.ca)==28284 and len(m.live_blocks)==48 and len(m.live_providers)==36
        coords=core.fixed_cells(m)
        o["status"]="ENVIRONMENT_REPLAY";save(o)
        native=core.fetch_gvsm(coords,o)
        assert o["source_windows"]==prior["source_windows"],"native window mismatch"
        assert o["native_joint_valid"]==prior["native_joint_valid"]==4165914
        assert o["native_unordered_pixels"]==prior["native_unordered_pixels"]==0
        arrays=core.integrate(coords,native,o);del native
        assert o["environment_support"]==prior["environment_support"]
        err=float(np.max(abs(arrays[1][0]-m.raw[:,-2])))
        assert err<1e-5
        o["native_1km_replay_error"]=err
        o["status"]="SUPPORT";save(o)
        admissions={}
        for i,levels in enumerate(RUNGS):
            tag="_".join(map(str,levels));pair,sp=core.support(m,coords,list(levels),arrays)
            assert int(pair.sum())==EXPECT[i] and sp["outer_blocks"]==BLOCKS[i] and sp["admitted"]
            assert sp==prior["support_gates"][tag]
            splits,used,support=census(m,pair)
            o["series"][tag]={"class":"primary" if i==0 else "posthoc_sensitivity","spatial_support":sp,"strict_support":support,"status":"READY" if support["admitted"] else "SUPPORT_STOP"}
            if support["admitted"]:admissions[tag]=(levels,pair,splits,used)
            save(o)
        for tag,(levels,pair,splits,used) in admissions.items():
            o["status"]="FITTING_"+tag;save(o)
            base=np.column_stack((m.raw[:,:-2],*[arrays[g][1] for g in levels if g>1]))
            names=["B"]+[f"R{g}" for g in levels]
            spatial=np.full((len(pair),len(names)),np.nan)
            for k in range(5):
                tr=pair&(m.spacefold!=k);te=pair&(m.spacefold==k)
                v,_=fit_all(m,arrays,levels,base,tr,te)
                spatial[te]=v
            assert np.isfinite(spatial[pair]).all()
            w=m.weights(("mask",None,pair));vals=w[pair]@spatial[pair]
            expected=ledger["primary"]["absolute_scores"] if len(levels)==6 else ledger["posthoc"]["ladders"][tag]["scores"]
            drift={n:float(abs(vals[i]-expected[n])) for i,n in enumerate(names)}
            assert max(drift.values())<1e-10,drift
            strict=np.full_like(spatial,np.nan);diagnostics=[]
            for tr,te,row in splits:
                v,d=fit_all(m,arrays,levels,base,tr,te)
                strict[te]=v;diagnostics.append({"fold":row["fold"],"fit":d})
                print("V60_FOLD",tag,row["fold"],int(te.sum()),flush=True)
            assert np.isfinite(strict[used]).all() and np.isnan(strict[~used]).all()
            o["series"][tag].update(status="SCORED",spatial_replay_error=drift,
                 strict=summarize(m,strict,used,names,splits),
                 spatial_on_same_strict_test_rows=summarize(m,spatial,used,names,splits),
                 fit_diagnostics=diagnostics)
            save(o)
        o["status"]="COMPLETE";o["primary_pass"]=o["series"]["1_2_5_10_25_50"].get("strict",{}).get("joint_pass",False)
        save(o)
        print("V60_RESULT="+json.dumps({"status":o["status"],"reference_artifact":o["reference_artifact"],"native_1km_replay_error":err,"series":{k:{x:y for x,y in v.items() if x!="fit_diagnostics"} for k,v in o["series"].items()},"primary_pass":o["primary_pass"]},allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
