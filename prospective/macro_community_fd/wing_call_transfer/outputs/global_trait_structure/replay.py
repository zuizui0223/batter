"""Rebuild every analysis table and both figures from pinned macro inputs in a fresh directory."""
import concurrent.futures
import argparse
import hashlib
import io
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

import pandas as pd

source = Path(__file__).resolve().parent
workspace = source.parents[1]
args=argparse.ArgumentParser()
args.add_argument("--download-inputs",action="store_true")
download=args.parse_args().download_inputs
(workspace/"work").mkdir(exist_ok=True)
root = Path(tempfile.mkdtemp(prefix="adaptation-replay-", dir=workspace/"work"))
out = root/"outputs"/source.name
out.mkdir(parents=True)
work = root/"work"
work.mkdir()
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLBACKEND="Agg")

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

inputs = ["v55b_global/macro_fd_v55b_predictions.csv","v55b_global/macro_fd_v55b_phylo.npz",
          "v51b_pair_overlap/macro_fd_v51b_membership.npz","v51b_pair_overlap/macro_fd_v51b_availability.npz",
          "phylacine_release.zip","guild_s2_original","eurobatrait_macro/06_foraging_habitat.csv"]
manifest = {"inputs":{}, "code":{}, "trees":[], "commands":[], "results":{},
            "versions":{k:importlib.metadata.version(k) for k in ["numpy","scipy","pandas","matplotlib","biopython","python-docx"]},
            "python":sys.version}
if download:
    direct={
        "phylacine_release.zip":"https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip",
        "guild_s2_original":"https://ndownloader.figshare.com/files/12702617",
        "eurobatrait_macro/06_foraging_habitat.csv":"https://ndownloader.figshare.com/files/38642870",
    }
    archives=[
        (15438654466,"f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b",inputs[:2]),
        (15431971976,"7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7",inputs[2:3]),
        (15396445256,"d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1",inputs[3:4]),
    ]
    for artifact,expected_hash,files in archives:
        raw=subprocess.check_output(["gh","api",f"repos/zuizui0223/batter/actions/artifacts/{artifact}/zip"])
        assert hashlib.sha256(raw).hexdigest()==expected_hash
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            for name in files:
                dst=work/name
                dst.parent.mkdir(exist_ok=True)
                member,=[k for k in archive.namelist() if Path(k).name==dst.name]
                dst.write_bytes(archive.read(member))
    def acquire(item):
        name,url=item
        dst=work/name
        dst.parent.mkdir(exist_ok=True)
        subprocess.run(["curl","-fsSL","--retry","2","-o",str(dst),url],check=True)
    with concurrent.futures.ThreadPoolExecutor() as pool:
        list(pool.map(acquire,direct.items()))
    pinned=json.loads((source/"replay_receipt.json").read_text(encoding="utf-8"))["inputs"]
for name in inputs:
    src = workspace/"work"/name
    dst = work/name
    dst.parent.mkdir(exist_ok=True)
    if not download:
        shutil.copyfile(src,dst)
    manifest["inputs"][name]=digest(dst)
    if download:
        assert manifest["inputs"][name]==pinned[name],name
for p in sorted(source.glob("*.py")):
    if p.name!=Path(__file__).name:
        shutil.copyfile(p,out/p.name)
        manifest["code"][p.name]=digest(out/p.name)
repo=work/"batter-macro-sync"
subprocess.run(["git","init","-q",str(repo)],check=True)
for sha in ["5f24daaa41d847adc1d4f15533c55b2f375bd70f","954712daf66579741ffc27b59f5c1e3da216a761","92c2da43a2769980af4dfd2bb3fc7843fe259b9a"]:
    subprocess.run(["git","-C",str(repo),"fetch","-q","--depth=1","--filter=blob:none","https://github.com/zuizui0223/batter.git",sha],check=True)
    subprocess.run(["git","-C",str(repo),"update-ref","refs/replay/"+sha,sha],check=True)
    manifest["trees"].append(sha)
subprocess.run(["git","-C",str(repo),"remote","add","origin","https://github.com/zuizui0223/batter.git"],check=True)
subprocess.run(["git","-C",str(repo),"config","remote.origin.promisor","true"],check=True)

def run(command):
    proc=subprocess.run([sys.executable,*command.split()],cwd=out,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (root/(command.replace(" ","_")+".log")).write_bytes(proc.stdout)
    if proc.returncode:
        raise RuntimeError(f"{command}: {proc.stdout[-2000:]!r}")
    return command

stages=[
    ["analyze.py","independent_paths.py","adaptation_program.py"],
    ["adaptation_program.py --support shared","adaptation_program.py --support substantial","adaptation_program.py --family-deletions","phylo_null.py"],
    ["overlap_divergence.py","forest_guild_transfer.py","forest_guild_transfer.py --holdout family","regional_guild_support.py"],
    ["predictive_phylo_null.py","habitat_transfer.py","observed_vertical_transfer.py"],
    ["vertical_cluster_check.py","adaptation_figure.py"],
    ["vertical_response_figure.py"],
]
assert not list(out.glob("*.csv"))
for stage in stages:
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        manifest["commands"].extend(pool.map(run,stage))
    print("Rebuilt",", ".join(stage),flush=True)
expected={p.name for p in source.iterdir() if p.suffix in {".csv",".png"}}
actual={p.name for p in out.iterdir() if p.suffix in {".csv",".png"}}
assert actual==expected,(actual-expected,expected-actual)
for name in sorted(actual):
    rebuilt=digest(out/name)
    original=digest(source/name)
    if rebuilt==original:
        status="byte-identical"
    elif name.endswith(".csv"):
        pd.testing.assert_frame_equal(pd.read_csv(out/name),pd.read_csv(source/name),rtol=1e-8,atol=1e-10)
        status="numeric-match"
    else:
        raise ValueError(f"Figure bytes differ: {name}")
    manifest["results"][name]={"rebuilt":rebuilt,"previous":original,"status":status}
manifest["input_mode"]="downloaded" if download else "workspace"
(source/("replay_download_receipt.json" if download else "replay_receipt.json")).write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")
print(root,len(actual),"verified",flush=True)
