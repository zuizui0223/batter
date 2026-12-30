import pandas as pd,numpy as np
def read(name):return pd.read_csv(name+'.csv')
s=read('species');a=read('sites');f=pd.read_csv('fits.csv.gz');p=read('profiles')
assert len(s)==369 and s.stems.notna().all() and s.stems_coverage.between(0,1).all()
assert f.groupby(['panel','model','term']).size().eq(20).all()
assert len(a)==156 and a.cell.nunique()==48 and a.DataSource_ID.nunique()==12
assert a.groupby('DataSource_ID')['sparse'].mean().abs().max()<1e-8
assert np.isclose(read('interaction').iloc[0].interaction,read('swap').iloc[2].observed)
assert read('payoff').iloc[0].cells==42
assert set(read('snapshot').Plot_ID)==set(p.Plot_ID)
assert p.groupby(['Plot_ID','filter']).size().eq(1).all()
assert p.gap.dropna().between(0,1).all() and (p.shots<=p.raw).all()
assert not read('matched').duplicated(['DataSource_ID','cell','filter']).any()
assert (read('optimum').query('cap==3').advantageous==0).all()
assert read('probability')['median'].between(-1,1).all()
assert len(pd.read_csv('cells.csv.gz'))==14470
print('All checks passed')
