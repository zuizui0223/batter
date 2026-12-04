"""Post-result diagnostic only: decompose old/new roster and mass differences."""
import io,json,zipfile,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cholesky,solve_triangular
import argparse

def main():
 ap=argparse.ArgumentParser();ap.add_argument("--input-dir",type=Path,required=True);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args();p=a.input_dir
 def checked(n,h):
  b=(p/n).read_bytes();assert hashlib.sha256(b).hexdigest()==h;return b
 old=json.loads(checked("external_guild_result.json","c9da6750b88f78d651293338badc08ea119356c2f45916942e088549d829a005"))
 new=json.loads(checked("wing_guild_lineage_result.json","e39cc8646a5e958cafc5e240ca7f2a8a9f6f14a4cbfb3c79c5c8b77ac6b212ac"))
 def member(n,m):
  with zipfile.ZipFile(io.BytesIO(checked(n,old["inputs"][n]))) as z:
   assert z.testzip() is None;b=z.read(m);assert hashlib.sha256(b).hexdigest()==old["member_hashes"][m];return b
 x=pd.read_csv(io.BytesIO(member("v34-acoustic-guild-validation.zip","candidate_table.csv")))
 x["species"]=x.Species.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
 w=pd.read_csv(io.BytesIO(member("physical-wing-guild-validation.zip","primary_LSA_physical.csv")))
 w["species"]=w["scientificName.iucn"].str.strip().str.lower().str.replace(r"\s+","_",regex=True)
 d=pd.DataFrame(old["labels"]).merge(x[["species","BM"]],on="species",validate="one_to_one").merge(w[["species","AR","WL_N_m2","mass_g_physical"]],on="species",validate="one_to_one")
 assert len(d)==73
 with np.load(io.BytesIO(member("v55b-regional-exposure.zip","macro_fd_v55b_phylo.npz")),allow_pickle=False) as z:K=pd.DataFrame(z["cov"],index=z["names"],columns=z["names"])
 rows=[]
 for scope,q in [("old42",d[d.guild.isin(["OA","NG","NF"])]),("old73",d)]:
  for m in ["BM","mass_g_physical"]:
   X=np.c_[np.ones(len(q)),q.guild.eq("OA").astype(float)]
   if scope=="old73":X=np.c_[X,q.guild.isin(["EA","ET"]).astype(float)]
   X=np.c_[X,np.log(q[m])];L=cholesky(K.loc[q.species,q.species].to_numpy(),lower=True);Xt=solve_triangular(L,X,lower=True)
   r={"scope":scope,"mass":m,"n":len(q)}
   for tr in ["AR","WL_N_m2"]:
    y=solve_triangular(L,np.log(q[tr]),lower=True);b=np.linalg.lstsq(Xt,y,rcond=None)[0];r[tr]=float(100*np.expm1(b[1]))
   rows.append(r)
 for tr in ["AR","WL_N_m2"]:assert abs(rows[0][tr]-old["open_narrow"]["primary"][tr]["percent"])<1e-9
 r={"scope":"old42/73 held roster and same covariance; post-result descriptive mass and intermediate guild sensitivity","contrasts":rows,"full97":{tr:new["models"]["full"]["lambda"]["1.0"]["contrasts"][tr]["open_narrow"]["percent"] for tr in ["AR","WL_N_m2"]},"old42_replayed":True}
 a.out.write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(r,indent=2))
if __name__=="__main__":main()
