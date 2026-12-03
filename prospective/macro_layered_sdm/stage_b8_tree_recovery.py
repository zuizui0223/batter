"""B8 frozen exact tree recovery; independent of response outcomes."""
import hashlib, io, json, pathlib, re, sys, zipfile
import numpy as np
import pandas as pd
from Bio import Phylo
import requests
OUT=pathlib.Path("b8_tree");OUT.mkdir(exist_ok=True)
P=pathlib.Path(__file__).resolve().parent
R={"status":"START","protocol":"0a97aec8d643c32b525b58db5a3d82130a18f63b","scope":"Exact original tree and nomenclatural candidates; no response fit"}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
    trait=pathlib.Path("crane_physical.zip").read_bytes()
    assert sha(trait)=="fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09"
    with zipfile.ZipFile(io.BytesIO(trait)) as z:
        assert z.testzip() is None
        h=[s for s in z.namelist() if s.endswith("/primary_LSA_physical.csv") or s=="primary_LSA_physical.csv"];assert len(h)==1
        b=z.read(h[0]);assert sha(b)=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"
    t=pd.read_csv(io.BytesIO(b));names0={s.strip().lower().replace(" ","_") for s in t["scientificName.iucn"]};assert len(names0)==280
    extra=set("artibeus_fimbriatus artibeus_obscurus chiroderma_doriae micronycteris_schmidtorum platyrrhinus_lineatus platyrrhinus_recifinus tonatia_bidens uroderma_magnirostrum vampyressa_pusilla platyrrhinus_helleri".split())
    traits=names0|extra;assert len(traits)==290
    target=set("artibeus_planirostris artibeus_lituratus artibeus_anderseni artibeus_phaeotis mesophylla_macconnelli platyrrhinus_helleri sturnira_luisi sturnira_giannae sturnira_ludovici uroderma_convexum uroderma_magnirostrum artibeus_fimbriatus sturnira_lilium glossophaga_soricina desmodus_rotundus myotis_nigricans myotis_levis histiotus_velatus molossus_molossus pygoderma_bilabiatum eptesicus_diminutus histiotus_montanus dermanura_anderseni dermanura_phaeotis".split())
    old=json.loads((P/"B6_TREE_BRIDGE.json").read_text());oldn=old["names"];K0=np.eye(len(oldn))
    for i,r in enumerate(old["lower_triangle"]):K0[i,:i+1]=r;K0[:i+1,i]=r
    want=traits|target|set(oldn)
    R["status"]="ACQUIRE";save()
    url="https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip"
    p=pathlib.Path("release.zip");n=0;h=hashlib.sha256()
    with requests.get(url,stream=True,timeout=(20,90)) as r:
        R["http"]=r.status_code;r.raise_for_status()
        with p.open("wb") as f:
            for x in r.iter_content(1024*1024):
                n+=len(x);assert n<=110*1024**2;h.update(x);f.write(x)
    assert n==106362537 and h.hexdigest()=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
    with zipfile.ZipFile(p) as z:
        hits=[x for x in z.namelist() if x.endswith("Complete_phylogeny.nex")];assert len(hits)==1
        raw=z.read(hits[0]);assert len(raw)==132041786 and sha(raw)=="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
    text=raw.decode("utf-8-sig");del raw;p.unlink()
    labels={k:v.lower() for k,v in re.findall(r"^\s*(\d+)\s+([A-Za-z_]+)[,;]?\s*$",text.split("TRANSLATE",1)[1].split(";",1)[0],re.M)}
    assert len(labels)==5831 and len(set(labels.values()))==5831
    labels={k:("perimyotis_subflavus" if v=="pipistrellus_subflavus" else v) for k,v in labels.items()}
    names=sorted(want&set(labels.values()));ix={s:i for i,s in enumerate(names)}
    records=[s.split("=",1)[1].strip().removeprefix("[&R]").strip() for s in text.splitlines() if re.match(r"\s*TREE\s",s,re.I)]
    assert len(records)==1000;del text
    draws=[]
    for j in range(25,1000,50):
        tree=Phylo.read(io.StringIO(records[j]),"newick");M=np.zeros((len(names),len(names)))
        def visit(node):
            tips=([ix[labels[node.name]]] if labels[node.name] in ix else []) if node.is_terminal() else [i for child in node.clades for i in visit(child)]
            if tips and node.branch_length is not None:
                assert np.isfinite(node.branch_length) and node.branch_length>=0
                M[np.ix_(tips,tips)]+=node.branch_length
            return tips
        assert sorted(visit(tree.root))==list(range(len(names)))
        depth=M.diagonal();assert depth.min()>40 and np.ptp(depth)<.05
        draws.append(M/np.sqrt(np.outer(depth,depth)))
    K=np.mean(draws,axis=0);assert np.allclose(K,K.T,atol=1e-12) and np.allclose(K.diagonal(),1,atol=1e-12)
    i=[ix[s] for s in oldn];err=float(np.max(abs(K[np.ix_(i,i)]-K0)));assert err<=1e-8
    mineig=float(np.linalg.eigvalsh(K).min());assert mineig>0
    np.savez_compressed(OUT/"phylogeny.npz",names=np.array(names),cov=K,draw_indices=np.arange(25,1000,50))
    R.update(status="TREE_READY",root_source_sha256="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1",tree_count=1000,selected_draws=list(range(25,1000,50)),tips=5831,matched_union=len(names),trait_matched=len(traits&set(names)),trait_missing=sorted(traits-set(names)),target_matched=sorted(target&set(names)),target_missing=sorted(target-set(names)),old35_max_error=err,min_eigenvalue=mineig,output_sha256=sha((OUT/"phylogeny.npz").read_bytes()));save()
if __name__=="__main__":
    try:main()
    except Exception as e:R.update(status="SOURCE_OR_SCHEMA_STOP",error_type=type(e).__name__,error=str(e)[:200]);save();raise
