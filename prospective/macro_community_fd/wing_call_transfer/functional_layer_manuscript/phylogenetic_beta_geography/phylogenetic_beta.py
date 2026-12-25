#!/usr/bin/env python3
"""Dated ancestral-partition TV on exact age windows; full potential range assemblages."""
import argparse,io,json,re,sys,zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.sparse import csr_matrix
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/"taxonomic_beta_geography"),str(HERE.parent/"functional_beta_geography")]
import functional_beta as fb
import taxonomic_beta as tb
AGES=np.array([0.,10.,30.,60.])
COLS=["recent_0_10","middle_10_30","deep_30_60"]
INDICES=list(range(25,1000,50))
TREEHASH="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
RELEASEHASH="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
def need(x,m):
    if not x:raise ValueError(m)
def load_tree_source(path):
    if path.suffix==".zip":
        need(fb.sha(path.read_bytes())==RELEASEHASH,"tree release SHA")
        with zipfile.ZipFile(path) as z:
            files=[s for s in z.namelist() if Path(s).name=="Complete_phylogeny.nex"]
            need(len(files)==1,"tree member uniqueness")
            raw=z.read(files[0])
    else:raw=path.read_bytes()
    need(fb.sha(raw)==TREEHASH,"dated tree exact SHA")
    s=raw.decode("utf-8-sig")
    m=re.search(r"\btranslate\s+(.*?);",s,re.I|re.S)
    need(m is not None,"Nexus translation")
    names={k:v.strip("'\"").lower() for k,v in (l.strip().split(maxsplit=1) for l in m.group(1).strip().split(","))}
    need(len(set(names.values()))==len(names),"unique translated species")
    trees=re.findall(r"^\s*(?:tree|utree)\s+[^=]+=([^;]+);",s,re.M|re.I)
    need(len(trees)==1000,"tree count")
    return names,trees

def branch_weights(newick,translate,names):
    tree=Phylo.read(io.StringIO(newick.strip()+";"),"newick")
    depths=tree.depths()
    leaves=tree.get_terminals()
    want={s:i for i,s in enumerate(names)}
    chosen={}
    for leaf in leaves:
        name=translate.get(leaf.name,leaf.name).lower()
        if name in want:
            need(want[name] not in chosen,"duplicate mapped tip")
            chosen[want[name]]=leaf
    need(len(chosen)==len(names),"missing tree tips")
    ds=np.array([depths[chosen[i]] for i in range(len(names))])
    H=float(np.median(ds));spread=float(np.ptp(ds));need(spread<=1e-3,"non-ultrametric mapped tips")
    ages={node:float(H-v) for node,v in depths.items()}
    for node in chosen.values():ages[node]=0.
    desc={};weights=defaultdict(lambda:np.zeros(5));parts=[];crown=None;allcount=len(names)
    selected={node:i for i,node in chosen.items()}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():key=(selected[node],) if node in selected else ()
        else:key=tuple(sorted(it for child in node.clades for it in desc[child]))
        desc[node]=key
        if len(key)==allcount:
            crown=ages[node] if crown is None else min(crown,ages[node])
        for child in node.clades:
            key=desc[child]
            if not key:continue
            bl=child.branch_length
            need(bl is not None and np.isfinite(bl) and bl>=0,"branch length")
            lo,hi=max(0.,ages[child]),max(0.,ages[node])
            need(hi>=lo-1e-3 and abs((hi-lo)-bl)<=1e-3,"branch-age replay")
            if len(key)==allcount:continue
            hi=max(lo,hi)
            v=np.array([max(0.,min(hi,b)-max(lo,a)) for a,b in zip(AGES[:-1],AGES[1:])])
            tail=max(0.,hi-max(lo,60.))
            need(abs(v.sum()+tail-(hi-lo))<1e-9,"branch integral")
            weights[key]+=np.r_[v/np.diff(AGES),tail,hi-lo]
            if hi>lo:parts.append((key,lo,hi))
    need(crown is not None and crown>0,"bat crown age")
    return dict(weights),parts,{"root_age":H,"mapped_crown_age":float(crown),"tip_depth_spread":spread,"clades":len(weights)}
def mat(weights,n):
    keys=list(weights);rows=[];cols=[]
    for j,k in enumerate(keys):
        rows.extend(k);cols.extend([j]*len(k))
    A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,len(keys)))
    W=np.stack([weights[k] for k in keys])
    need(np.isfinite(W).all() and W.min()>=0,"finite branch weights")
    return A,W
def calc(D,A,W):
    B=D@A;B.data=np.abs(B.data)
    return .5*(B@W)
def check_y(Y,d):
    need(np.isfinite(Y).all() and Y.min()>-1e-10,"finite distance")
    s=d.species_T.to_numpy()
    need(np.max(Y[:,0]-s)<1e-8 and np.max(np.diff(Y[:,:3],axis=1))<1e-8,"ancestral partition contraction")
    need(np.max(abs(Y[:,4]-Y[:,:3]@np.diff(AGES)-Y[:,3]))<1e-8,"integral identity")
    need(np.max(abs(Y[s<1e-12]))<1e-10 if (s<1e-12).any() else True,"zero edge")
def direct_slices(D,parts,obs):
    # Midpoint evaluation of piecewise constant time slices; independent of branch integration formula.
    ids=np.linspace(0,D.shape[0]-1,5,dtype=int);err=0.
    for i in ids:
        x=D[i].toarray().ravel();nonzero=set(np.flatnonzero(x))
        relevant=[(k,a,b,float(x[list(k)].sum())) for k,a,b in parts if any(j in nonzero for j in k)]
        for j,(lo,hi) in enumerate(zip(AGES[:-1],AGES[1:])):
            knots=sorted(set([lo,hi]+[v for k,a,b,s in relevant for v in (a,b) if lo<v<hi]))
            total=0.
            for a,b in zip(knots[:-1],knots[1:]):
                t=(a+b)/2
                total+=(b-a)*.5*sum(abs(s) for k,l,h,s in relevant if l<=t<h)
            err=max(err,abs(total/(hi-lo)-obs[i,j]))
    need(err<1e-8,"time slice replay");return float(err)
def fit(d,Y):
    a=d.copy()
    for i,k in enumerate(COLS):a[k]=Y[:,i]
    r,A=tb.fit(a,COLS,True)
    if r["status"]!="EVALUATED":return r,A
    v=r["vertical_minus_climate"]
    r["specificity"]=v[COLS[0]]-v[COLS[2]]
    return r,A
def replay_edges(d,prior):
    need(len(d)==len(prior) and list(d[["cell_a","cell_b"]].itertuples(index=False,name=None))==list(prior[["cell_a","cell_b"]].itertuples(index=False,name=None)),"edge geometry replay")
    errors=[]
    for c in prior:
        if c not in d:continue
        if pd.api.types.is_numeric_dtype(prior[c]):
            errors.append(float(np.max(abs(d[c].to_numpy()-prior[c].to_numpy()))))
        else:need(d[c].astype(str).equals(prior[c].astype(str)),"edge category replay "+c)
    e=max(errors);need(e<1e-10,"edge values replay");return e
def perm_null(D,A,W,form,groups,obs):
    # Aggregate over identical descendant clades shared by the 20 trees before randomization.
    # Column permutations exchange the complete lineage identity while range maps stay fixed.
    rng=np.random.default_rng(20261203);c=form[1]-form[0];out=[]
    use=np.any(W[:,:3]>0,axis=1);A=A[:,use];W=W[use,:3]
    for j in range(999):
        p=np.arange(D.shape[1])
        for ix in groups:
            if len(ix)>1:p[ix]=rng.permutation(ix)
        if j in (0,998):
            for ix in groups:need(np.array_equal(np.sort(p[ix]),np.sort(ix)),"stratum permutation")
        B=D[:,p]@A;B.data=np.abs(B.data)
        b=.5*np.asarray(B.T@c).ravel()@W
        out.append(np.r_[b,b[0]-b[2]])
    v=np.array(out);need(np.isfinite(v).all(),"null finite")
    labels=COLS+["specificity"];rows=[]
    for j,k in enumerate(labels):
        x=v[:,j];o=obs[k];lo=(1+int((x<=o).sum()))/1000;hi=(1+int((x>=o).sum()))/1000
        rows.append({"endpoint":k,"observed":o,"null_mean":float(x.mean()),"null_interval":np.quantile(x,[.025,.975]).tolist(),"p":min(1.,2*min(lo,hi))})
    order=np.argsort([r["p"] for r in rows[:3]]);prev=0.
    for j,i in enumerate(order):prev=max(prev,min(1.,(3-j)*rows[i]["p"]));rows[i]["p_holm_secondary"]=prev
    return rows,pd.DataFrame(v,columns=labels)
def main():
    p=argparse.ArgumentParser();p.add_argument("--phylacine",type=Path,required=True);p.add_argument("--trees",type=Path,required=True);p.add_argument("--v78",type=Path,required=True);p.add_argument("--prior",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    eraw,=fb.archived(a.v78,fb.ENVZIP,[("full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95")])
    priorraw,=fb.archived(a.prior,"91be929c44d1944e99bc06f77e8be95c7316bcf096412c0aced0515d26f3fe7a",[("edges.csv","f02b7524dab378d825b97f4ae0dbbd63426aa54934aafef724f9ebec5d856fc3")])
    prior=pd.read_csv(io.BytesIO(priorraw))
    env=pd.read_csv(io.BytesIO(eraw));need(len(env)==2487 and env.block.nunique()==232,"environment roster")
    env["cell"]=env.row*360+env.col;env,sc=fb.env_features(env)
    names,fam,M,audit=fb.ranges(a.phylacine);need(audit["range_count_sum"]==335117,"source range counts")
    flab,glab,gen=tb.labels(names,fam,a.phylacine);groups,meta=tb.strata(M,env)
    need(len(groups)==28 and meta["movable_species"]==1137,"null strata replay")
    settings={}
    for setting,num in (("rook",3984),("queen",7684),("richer",3602)):
        d,D,ends,support,replay=tb.edges(env,sc,M,flab,glab,setting)
        need(len(d)==num and d.region.nunique()==4,"edge support "+setting)
        settings[setting]={"d":d,"D":D,"ends":ends,"support":support}
    replay=replay_edges(settings["rook"]["d"],prior)
    trans,trees=load_tree_source(a.trees)
    accum=defaultdict(lambda:np.zeros(5));tree_audit=[];tree_results=[];first=None
    d,D=settings["rook"]["d"],settings["rook"]["D"]
    Ysum=np.zeros((len(d),5));direct_error=0.
    for j in INDICES:
        w,parts,rec=branch_weights(trees[j],trans,names);rec["tree_index"]=j;tree_audit.append(rec)
        for k,v in w.items():accum[k]+=v/len(INDICES)
        A,W=mat(w,len(names));Y=calc(D,A,W);check_y(Y,d);Ysum+=Y/len(INDICES)
        r,_=fit(d,Y);need(r["status"]=="EVALUATED","tree regression support")
        tree_results.append({"tree_index":j,"specificity":r["specificity"],"vertical_minus_climate":r["vertical_minus_climate"],"effects":r["effects"],"weighted_means":(fb.wts(d)@Y).tolist()})
        if first is None:direct_error=direct_slices(D,parts,Y);first=j
        print("TREE_DONE "+str(j),flush=True)
    A,W=mat(accum,len(names));ensemble=calc(D,A,W);ensemble_err=float(np.max(abs(ensemble-Ysum)));need(ensemble_err<1e-8,"ensemble aggregation")
    result={"status":"COMPLETE","source_tree_sha256":TREEHASH,"tree_indices":INDICES,"tree_audit":tree_audit,
            "range_audit":audit,"null_support":meta,"unique_ensemble_clades":A.shape[1],"previous_edge_replay_error":replay,
            "direct_time_slice_replay_error":direct_error,"ensemble_replay_error":ensemble_err,"settings":[],"tree_results":tree_results}
    for setting,dat in settings.items():
        d,D,ends=dat["d"],dat["D"],dat["ends"];Y=calc(D,A,W);check_y(Y,d)
        r,form=fit(d,Y);need(r["status"]=="EVALUATED","ensemble fit support")
        row={"setting":setting,"edges":len(d),"support":dat["support"],"weighted_mean":dict(zip(COLS+["older_tail_Myr","integrated_Myr"],(fb.wts(d)@Y).tolist())),"conditional":r,"regions":{},"omission":{}}
        for reg in sorted(d.region.unique()):
            ix=(d.region==reg).to_numpy()
            row["regions"][reg]=fit(d.loc[ix].reset_index(drop=True),Y[ix])[0]
            row["omission"][reg]=fit(d.loc[~ix].reset_index(drop=True),Y[~ix])[0]
        if setting=="rook":
            # Fit same edge controls conditional on observed total species turnover.
            row["prediction"]=fb.cv(d,Y[:,:3],ends,env,tb.BASE+["species_T"])
            obs={**r["vertical_minus_climate"],"specificity":r["specificity"]}
            row["null"],draws=perm_null(D,A,W,form,groups,obs)
            draws.to_csv(a.out/"null_draws.csv",index=False)
            d=d.copy()
            for j,k in enumerate(COLS+["older_tail_Myr","integrated_Myr"]):d[k]=Y[:,j]
            d.to_csv(a.out/"edges.csv",index=False)
        result["settings"].append(row)
    primary=result["settings"][0];s=primary["conditional"]["specificity"];sign=np.sign(s)
    n=sum(np.sign(r["specificity"])==sign for r in tree_results)
    pval=next(r["p"] for r in primary["null"] if r["endpoint"]=="specificity")
    checks={"p_below_05":bool(pval<.05),"all_region_same_sign":bool(all(v.get("status")=="EVALUATED" and np.sign(v["specificity"])==sign for v in primary["regions"].values())),
            "all_omission_same_sign":bool(all(v.get("status")=="EVALUATED" and np.sign(v["specificity"])==sign for v in primary["omission"].values())),
            "tree_same_sign_count":int(n),"tree_gate":bool(n>=16),
            "sensitivities_same_sign":bool(all(np.sign(v["conditional"]["specificity"])==sign for v in result["settings"][1:]))}
    checks["admission_pass"]=bool(sign!=0 and all(v for k,v in checks.items() if k!="tree_same_sign_count"))
    result["primary_gate"]=checks
    (a.out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("PHYLO_BETA_RESULT "+json.dumps(result,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()
