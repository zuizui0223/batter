"""Append source-native Africa/Asia auxiliary tables, not formal forest model inputs."""
from pathlib import Path
import sqlite3,sys
import pandas as pd
p=Path(__file__).parent
c=sqlite3.connect(sys.argv[1]);d=pd.read_csv(p/'new/kenya2023_table3.csv',keep_default_na=False);assert len(d)==20
assert [sum(d[k].isin(['x','[x]'])) for k in ['ground_acoustic','mast20','mast35']]==[18,10,8]
d['source_doi']='10.3390/biology12081116';d['source_locator']='Table 3 p8';d['admission']='semi-arid auxiliary incidence; blanks not absence; [x] indistinguishable Mops; nonpaired ground vs mast sites'
d.to_sql('macro_kenya2023_table3',c,if_exists='fail',index=False)
pd.read_csv(p/'new/africa_asia_source_ledger.csv').to_sql('macro_africa_asia_source_ledger',c,if_exists='fail',index=False)
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
c.close()
