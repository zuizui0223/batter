"""Deterministically shard full held-forest predictions for practical Git review."""
from pathlib import Path
import pandas as pd
O=Path(__file__).resolve().parent
p=O/'predictions.csv.gz';d=pd.read_csv(p)
for f in O.glob('predictions.part*.csv.gz'):f.unlink()
for i,start in enumerate(range(0,len(d),6000)):
    d.iloc[start:start+6000].to_csv(O/f'predictions.part{i:02d}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
p.unlink()
p=O/'folds.csv'
pd.read_csv(p).to_csv(O/'folds.csv.gz',index=False,compression={'method':'gzip','mtime':0})
p.unlink()

p=O/'paired_gains.csv'
pd.read_csv(p).to_csv(O/'paired_gains.csv.gz',index=False,compression={'method':'gzip','mtime':0})
p.unlink()
