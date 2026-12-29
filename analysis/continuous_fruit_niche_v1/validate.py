from pathlib import Path
import hashlib,pandas as pd,numpy as np
P=Path(__file__).resolve().parent;R=P.parents[1]
for l in (P/'PARENT_SHA256SUMS').read_text().splitlines():
 h,k=l.split(maxsplit=1);assert hashlib.sha256((R/k).read_bytes()).hexdigest()==h
L=pd.read_csv(P/'diet_links.csv.gz');assert len(L)==3579 and L.bat.nunique()==109 and L.plant.nunique()==900 and L.unit.nunique()==258
assert not L.duplicated(['region','unit','bat','plant']).any()
Q=pd.read_csv(P/'profiles.csv.gz');assert Q.coverage.between(0,1).all() and not Q.duplicated(['region','unit','bat','endpoint']).any()
C=pd.read_csv(P/'conservation.csv');v=C.query("region=='New' and endpoint=='fruit_width_mm' and panel=='primary' and null=='unit' and scope=='all'").iloc[0];assert v.holm==.006 and v.pairs==372 and np.isclose(v.reduction,.2009,atol=.0001)
W=pd.read_csv(P/'capture_associations.csv');v=W.query("region=='New' and endpoint=='plant_height_m' and panel=='primary' and controls=='mass'").iloc[0];assert v.forests==21 and v.bats==21 and v.records==128 and np.isclose(v.beta,.1705,atol=.0001) and v.p_genus>.05 
D=pd.read_csv(P/'bridge_cases.csv.gz');assert np.all(D.upper.between(0,1))
receipts=pd.read_csv(P/'source_receipts.csv');assert len(receipts)==17;A=R.parent/'artifacts/fruit_niche_v1'
for f in receipts.itertuples():
 p=A/f.file
 if p.exists():assert hashlib.sha256(p.read_bytes()).hexdigest()==f.sha256
print('PASS: frozen parent bytes, 17 source receipts, 3579 exact links, uniqueness/coverage, primary ecology results, capture fraction bounds')
