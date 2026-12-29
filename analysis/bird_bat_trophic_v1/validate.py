from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent
s=pd.read_csv(P/'summaries.csv');a=pd.read_csv(P/'associations.csv');q=pd.read_csv(P/'profiles.csv.gz')
assert not q.duplicated(['dataset','guild','unit','animal','endpoint']).any()
assert q.coverage.between(0,1).all() and (q.known<=q.total).all()
assert a.query("status=='fit'").studies.ge(3).all() and a.query("status=='fit'").species.ge(6).all()
assert a.query("status=='insufficient'").beta.isna().all()
x=s.query("dataset=='ATLANTIC' and endpoint=='fruit_seed_ratio' and panel=='primary' and scope=='mass_10_100'").set_index('guild')
assert np.isclose(x.loc['bat','species_median'],6.696163,rtol=1e-6) and np.isclose(x.loc['bird','species_median'],2.103543,rtol=1e-6)
assert pd.read_csv(P/'mixed_units.csv').unit.nunique()==1
print('PASS: unique profiles, coverage, minimum study and species gate, insufficient status, exploratory result and mixed unit.')
