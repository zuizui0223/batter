"""python3 main.py : the one planned test (PLAN.md), run once"""
from lib import *
d=add_traits(pd.read_csv('inputs/openness_new.csv')); d=d[((d.region=='Cansiglio')&(d.n>=20))|((d.region=='Germany')&(d.n>=10))|(d.region=='France')|(d.region=='Cevennes')]
print(d.groupby('region').V.agg(['size','count']).to_string()); r=pool(d,'V',n=19999); print({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()}); pd.DataFrame([{**r,'regions':str(r['regions'])}]).to_csv('results/main.csv',index=False); d.to_csv('results/main_rows.csv',index=False)
