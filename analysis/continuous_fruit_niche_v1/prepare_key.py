import pandas as pd,re
def key(x):
 if pd.isna(x):return None
 x=str(x).strip().replace('_',' ').lower()
 m=re.fullmatch(r'([a-z]+) ([a-z]+(?:-[a-z]+)?)',x)
 return x if m and m[2] not in ('sp','spp','cf','aff','indet','unknown','morphospecies','nov','spec') else None
