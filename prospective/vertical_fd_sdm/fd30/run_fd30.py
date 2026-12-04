import argparse, hashlib, io, itertools, json, pathlib, re, subprocess, tempfile, zipfile
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
import requests

ROOT=pathlib.Path(__file__).resolve().parent
M=json.loads((ROOT/"margins.json").read_text())
OUT=pathlib.Path("fd30_out")
OUT.mkdir(exist_ok=True)
def req(x,msg):
    if not x: raise AssertionError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def verify_pdf():
    # No guessed values; if accessible, cross-check all ten table rows and four counts.
    try:
        r=requests.get(M["pdf"],timeout=(10,30));r.raise_for_status()
        b=r.content
        req(b.startswith(b"%PDF") and len(b)<20000000,"PDF format/size")
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"source.pdf";p.write_bytes(b)
            txt=subprocess.check_output(["pdftotext","-layout",str(p),"-"],text=True)
    except (requests.RequestException,OSError,subprocess.CalledProcessError) as e:
        return {"status":"transcribed_web_publisher_table_pdf_runner_unavailable","reason":str(e)[:250]}
    checks=[]
    for name,*vals in M["species"]:
        label=name.replace("_"," ")
        # extract four integer cells after species name; possible author/year preceding the cells
        pat=re.compile(r"\b"+re.escape(label)+r"\b",re.I)
        lines=[l for l in txt.splitlines() if pat.search(l)]
        hits=[]
        for l in lines:
            tail=pat.split(l,maxsplit=1)[1]
            nums=[int(x.replace(",","")) for x in re.findall(r"(?<![\d.])\d[\d,]*(?![\d.])",tail)]
            if len(nums)>=4 and nums[-4:]==vals:hits.append(True)
            # Some layouts have a total as fifth numeric column.
            if len(nums)>=5 and nums[-5:-1]==vals and nums[-1]==sum(vals):hits.append(True)
        checks.append({"species":name,"matched":bool(hits)})
    counts=[1736,3797,5612,4187]
    normalized=txt.replace(",","")
    count_presence={str(k):bool(re.search(r"\b"+str(k)+r"\b",normalized)) for k in counts}
    ok=all(x["matched"] for x in checks) and all(count_presence.values())
    return {"status":"pdf_text_rows_verified" if ok else "pdf_retrieved_text_row_check_incomplete","pdf_sha256":sha(b),"bytes":len(b),"table2_row_checks":checks,"table4_count_presence":count_presence,
            "note":"Table 4 count presence is not positional cell verification. Transcription retained as published web table; any incomplete row check requires manual review before promotion."}
def vertices(n,H,L):
    S=len(n);V=[];W=[];patterns=0
    for low in itertools.combinations(range(S),L):
        low=np.array(low,dtype=int)
        lo=n.copy();hi=n.copy();lo[low]=1;hi[low]=n[low]-1
        if np.any(lo>hi) or lo.sum()>H or hi.sum()<H:continue
        patterns+=1
        free=np.flatnonzero(hi>lo)
        if not len(free):V.append(lo.copy())
        for j in free:
            oth=free[free!=j]
            for bits in itertools.product([0,1],repeat=len(oth)):
                x=lo.copy();x[oth]=lo[oth]+np.asarray(bits,dtype=int)*(hi[oth]-lo[oth]);x[j]=H-int(x.sum()-x[j])
                if lo[j]<=x[j]<=hi[j]:V.append(x)
        target=n*H/n.sum()
        x=np.clip(np.floor(target).astype(int),lo,hi)
        # Closest-to-proportional feasible integer witness under the box/sum.
        while x.sum()!=H:
            if x.sum()<H:
                j=int(np.argmax(np.where(x<hi,target-x,-np.inf)));x[j]+=1
            else:
                j=int(np.argmax(np.where(x>lo,x-target,-np.inf)));x[j]-=1
        W.append(x)
    V=np.unique(np.asarray(V),axis=0);W=np.unique(np.asarray(W),axis=0)
    for A in [V,W]:
        req(A.ndim==2 and len(A)>0,"empty feasible set")
        req(np.all(A>=1) and np.all(A<=n) and np.all(A.sum(1)==H),"invalid upper allocations")
        req(np.all((A<n).sum(1)==L),"invalid lower richness")
    return V,W,patterns
def evaluate(A,n,D,idx,weight):
    nn=n[idx];p=nn/nn.sum() if weight=="capture" else np.ones(len(nn))/len(nn)
    J=np.eye(len(p))-np.ones((len(p),len(p)))/len(p)
    eig=np.linalg.eigvalsh(-J@D@J/2)
    req(eig.min()>-1e-9,"negative type")
    gamma=float(p@D@p);req(gamma>1e-12,"zero gamma")
    h=A[:,idx]/nn*p
    l=p-h;w=h.sum(axis=1)
    ah=np.einsum("bi,ij,bj->b",h,D,h)
    al=np.einsum("bi,ij,bj->b",l,D,l)
    alpha=np.divide(ah,w,out=np.zeros_like(w),where=w>1e-12)+np.divide(al,1-w,out=np.zeros_like(w),where=1-w>1e-12)
    beta=(gamma-alpha)/gamma
    req(np.min(beta)>-1e-8 and np.max(beta)<1+1e-8,"Rao fraction range")
    return np.clip(beta,0,1),gamma,float(eig.min())
def main():
    a=argparse.ArgumentParser();a.add_argument("--traits",type=pathlib.Path);arg=a.parse_args()
    verification=verify_pdf()
    # When PDF text extraction does not reproduce all rows, no automatic source promotion.
    result={"source":M["source"],"verification":verification,"status":"partial_identification_not_q_validation","habitats":{},"cross_habitat":[]}
    traits=None
    if arg.traits:
        b=arg.traits.read_bytes()
        req(sha(b)=="fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","trait ZIP digest")
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            paths=[p for p in z.namelist() if p.endswith("/primary_LSA_physical.csv") or p=="primary_LSA_physical.csv"]
            req(len(paths)==1,"trait member")
            bb=z.read(paths[0])
        req(sha(bb)=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b","trait member digest")
        t=pd.read_csv(io.BytesIO(bb))
        t["name"]=t["scientificName.iucn"].astype(str).str.lower().str.replace(" ","_",regex=False)
        cols=["AR","WL_N_m2","mass_g_physical"]
        X=t[cols].to_numpy(float);req(len(t)==280 and np.all(np.isfinite(X)) and np.all(X>0),"trait scale")
        X=np.log(X);X=(X-X.mean(0))/X.std(0,ddof=0)
        req(t.name.is_unique,"trait names")
        traits={name:x for name,x in zip(t.name,X)}
    for habitat,col in [("fragment",[0,2]),("reforestation",[1,3])]:
        names=[];n=[]
        for name,*v in M["species"]:
            total=sum(v[i] for i in col)
            if total>0:names.append(name);n.append(total)
        n=np.array(n,dtype=int);m=M["table4"][habitat]
        req(n.sum()==m["lower"]+m["upper"] and len(n)==m["upper_richness"],"source margins mismatch")
        V,W,P=vertices(n,m["upper"],m["lower_richness"])
        r={"n_species":len(n),"n_captures":int(n.sum()),"species":names,"totals":n.tolist(),"upper_count":m["upper"],"lower_count":m["lower"],"feasible_presence_patterns":P,"distinct_vertices":len(V),"low_witnesses":len(W),"pooled_capture_rate_ratio":(m["upper"]/m["upper_effort"])/(m["lower"]/m["lower_effort"]),"domains":[]}
        domains=[("taxonomic",np.arange(len(n)),np.ones((len(n),len(n)))-np.eye(len(n)))]
        if traits is not None:
            idx=np.array([i for i,s in enumerate(names) if s in traits],int)
            r["wing_match"]={"species":[names[i] for i in idx],"n_species":len(idx),"n_captures":int(n[idx].sum()),"capture_coverage":float(n[idx].sum()/n.sum())}
            if len(idx)>=3:
                Z=np.array([traits[names[i]] for i in idx]);domains.append(("wing",idx,cdist(Z,Z)))
        for domain,idx,D in domains:
            for wt in ["capture","equal_species"]:
                v,g,e=evaluate(V,n,D,idx,wt);w,_,_=evaluate(W,n,D,idx,wt)
                im=int(v.argmax());il=int(w.argmin())
                r["domains"].append({"domain":domain,"weight":wt,"matched_species":[names[i] for i in idx],"gamma":g,"min_eig":e,"safe_lower":0.0,"feasible_low":float(w[il]),"exact_max_under_margins":float(v[im]),"low_upper_counts":W[il].tolist(),"max_upper_counts":V[im].tolist()})
        result["habitats"][habitat]=r
    f=result["habitats"]["fragment"];g=result["habitats"]["reforestation"]
    for x in f["domains"]:
        for y in g["domains"]:
            if (x["domain"],x["weight"])!=(y["domain"],y["weight"]):continue
            result["cross_habitat"].append({"domain":x["domain"],"weight":x["weight"],"fragment_greater_feasible":x["exact_max_under_margins"]>y["feasible_low"],"reforestation_greater_feasible":y["exact_max_under_margins"]>x["feasible_low"],"same_exact_species":x["matched_species"]==y["matched_species"]})
    (OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD30_RESULT "+json.dumps(result,allow_nan=False))
if __name__=="__main__":main()
