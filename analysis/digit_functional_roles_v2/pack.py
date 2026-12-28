"""Deterministically package large tables for Git, leaving raw CSVs for local inspection."""
from pathlib import Path
import gzip
O=Path(__file__).resolve().parent
for f in ['effects.csv','primary_deletions.csv','coverage.csv','diagnostics.csv','nested.csv','holdout.csv']:
    p=O/f
    (O/(f+'.gz')).write_bytes(gzip.compress(p.read_bytes(),compresslevel=9,mtime=0))
