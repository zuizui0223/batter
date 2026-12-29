from pathlib import Path
import gzip,hashlib
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parent
def read(n):return pd.read_csv(P/n)
def git_blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\x00'+b).hexdigest()
assert hashlib.sha256((P/'PLAN.md').read_bytes()).hexdigest()=='c0568fa6917af655213374c953e2374a35d81ac663c2d05b043fffdca2fd1109'
assert git_blob((P/'input_pr165_diets.csv.gz').read_bytes())=='73398fd51075303c7847229462fdf25cdf899471'
assert git_blob((P/'input_pr168_montana.csv.gz').read_bytes())=='3526ad9d73d4d6891b78b5371f40342ef906d202'
assert git_blob(gzip.decompress((P/'input_pr168_china.csv.gz').read_bytes()))=='073fbe524ae8e24ebff68fddcb4b4cfb7afa9682'
c=read('conservation.csv');a=c.query("panel=='primary' and null=='unit' and scope=='all'")
assert len(a)==3 and (a.holm_function>=.05).all()
s=read('slopes.csv');a=s.query("panel=='primary'");assert len(a)==9 and (a.holm>=.05).all()
assert np.isclose(a.query("endpoint=='size' and trait=='mass'").beta.iloc[0],.061853,atol=1e-6)
p=read('profiles.csv.gz');assert (p.matched<=p.total).all() and p.coverage.between(0,1).all()
assert not p.duplicated(['unit','bat','endpoint']).any()
m=read('macro_bridge_profiles.csv');assert m.height.notna().sum()==0
for f in ['profiles','order_incidence']:
 if (P/(f+'.csv')).exists():assert gzip.decompress((P/(f+'.csv.gz')).read_bytes())==(P/(f+'.csv')).read_bytes()
print('PASS frozen plan and input blobs, profile uniqueness and coverage, primary inference and bridge coverage, gzip roundtrip')
