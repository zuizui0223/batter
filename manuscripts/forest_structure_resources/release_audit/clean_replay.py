"""Re-execute four immutable, already archived analysis scripts; compare all saved scalar values."""
from pathlib import Path
import json, subprocess, hashlib, re, math, sys, time
ROOT=Path.cwd()
BASE="0e2cc3e0a8d6a139402907cd2c4b1b4183667c8e"
SP="prospective/held_forest_configuration_spine/"
JR="prospective/matched_rank_functional_geometry/"
JOBS=[
    ("G1",SP+"run.cjs","0f8208eea1c777131251b5b82f89d452a43fde26",SP+"RESULT.json","8e1d2b3b9314e86d142be40235b38e769fa44953"),
    ("G2",SP+"strong_fd.cjs","3dc2b445643e86197a85070a9bbc7f71734c656c",SP+"STRONG_FD_RESULT.json","2e750d308352c5e3d6b1d54a344682511cca325f"),
    ("G3",SP+"fd_alignment.cjs","52b90fc7504992fd3f96ffafd8ddee2ce8d4cd25",SP+"FD_ALIGNMENT_RESULT.json","ab467afb026050fed344619786936090cba02bb2"),
    ("G6",JR+"run.cjs","f9ea50f7c984da24e59ae4e35dd44708f78b5c67",JR+"RESULT.json","6fa9a4d12487da0a5b464c83efac7581672c29c3"),
]
def git(*args): return subprocess.check_output(["git",*args])
def blob(b): return hashlib.sha1(("blob %d\0"%len(b)).encode()+b).hexdigest()
def read(path, sha=None):
    raw=git("show",BASE+":"+path)
    if sha and blob(raw)!=sha: raise ValueError("archive blob mismatch "+path)
    return json.loads(raw)
def exists(ref):
    return subprocess.run(["git","cat-file","-e",ref+"^{commit}"],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0
def fetch(ref):
    if not exists(ref): subprocess.run(["git","fetch","--no-tags","--depth=1","origin",ref],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    if not exists(ref): raise ValueError("missing commit "+ref)
fetch(BASE)
receipt={"base":BASE,"node":subprocess.check_output(["node","--version"],text=True).strip(),"git":git("--version").decode().strip(),"numeric_tolerance":"abs(a-b) <= 1e-9*(1+abs(expected))","runs":[]}
for name,script,scriptsha,expectedpath,expectedsha in JOBS:
    rec={"id":name,"script":script,"script_blob":scriptsha,"archive":expectedpath,"archive_blob":expectedsha,"checks":0,"numeric_checks":0,"max_absolute_error":0.0,"max_scaled_error":0.0,"mismatches":[],"source_pins":[]}
    try:
        raw=git("show",BASE+":"+script)
        if blob(raw)!=scriptsha or Path(script).read_bytes()!=raw: raise ValueError("script differs from pin")
        for ref in re.findall(r'"ref"\s*:\s*"([0-9a-f]{40})"',raw.decode()):
            fetch(ref)
        expected=read(expectedpath,expectedsha)
        # Archived wrappers contain the complete result split into summary and ledger files.
        # Join those files before comparison, not just the headline numbers.
        expected={k:v for k,v in expected.items() if k not in ["protocol","execution","code_commit"]}
        if name=="G1":
            for key,sc in expected["scenarios"].items():
                sc.update(read(SP+key+"_predictions.json"))
        if name=="G2":
            expected["ledgers"]={key:read(SP+"strong_fd_"+key+"_ledger.json") for key in expected["results"]}
        if name=="G3":
            for key,sc in expected["results"].items(): sc["details"]=read(SP+"FD_ALIGNMENT_"+key+"_LEDGER.json")
        for s in expected.get("sources",[]):
            fetch(s["ref"])
            actual=blob(git("show",s["ref"]+":"+s["path"]))
            if actual!=s["blob"]: raise ValueError("input mismatch "+s["path"])
            rec["source_pins"].append({"ref":s["ref"],"path":s["path"],"blob":actual})
        t=time.monotonic()
        out=json.loads(subprocess.check_output(["node",script],timeout=180))
        rec["seconds"]=round(time.monotonic()-t,3)
        def mismatch(path,reason):
            if len(rec["mismatches"])<30: rec["mismatches"].append({"path":path,"reason":reason})
            rec["mismatch_count"]=rec.get("mismatch_count",0)+1
        def compare(a,b,p="$"):
            if isinstance(a,dict) and isinstance(b,dict):
                if a.keys()!=b.keys(): mismatch(p,"keys expected-only "+str(sorted(a.keys()-b.keys()))+" actual-only "+str(sorted(b.keys()-a.keys())))
                for k in a.keys()&b.keys(): compare(a[k],b[k],p+"."+k)
            elif isinstance(a,list) and isinstance(b,list):
                if len(a)!=len(b): mismatch(p,"array length")
                for i,(x,y) in enumerate(zip(a,b)): compare(x,y,p+"["+str(i)+"]")
            else:
                rec["checks"]+=1
                if type(a) in (int,float) and type(b) in (int,float):
                    rec["numeric_checks"]+=1
                    err=abs(a-b);sc=err/(1+abs(a))
                    rec["max_absolute_error"]=max(rec["max_absolute_error"],err)
                    rec["max_scaled_error"]=max(rec["max_scaled_error"],sc)
                    if not math.isfinite(err) or sc>1e-9: mismatch(p,"numeric mismatch")
                elif type(a)!=type(b) or a!=b: mismatch(p,"scalar mismatch")
        compare(expected,out)
        rec["status"]="PASS" if not rec["mismatches"] else "DIFFERENCE"
    except Exception as e:
        rec["status"]="EXECUTION_ERROR";rec["error"]=str(e)[:400]
    receipt["runs"].append(rec)
    print(name,rec["status"],rec["checks"],rec["max_scaled_error"],flush=True)
receipt["total_checks"]=sum(x["checks"] for x in receipt["runs"])
receipt["all_pass"]=all(x["status"]=="PASS" for x in receipt["runs"])
Path("release_receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+"\n")
print("RECEIPT="+json.dumps(receipt,ensure_ascii=True,separators=(",",":")),flush=True)
sys.exit(0 if receipt["all_pass"] else 1)
