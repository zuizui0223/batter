"""MD4G2 source-integrity/readback audit only; no new animal-level inference."""
from pathlib import Path
import sys,io,zipfile,hashlib,json
from collections import Counter
import numpy as np
import pandas as pd
p,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
assert sha(p.read_bytes())=='087a1ff525ec7496c0443ff53c7a278027900a197f7a1f94dce0d9903666d97b'
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    b=z.read('19596787/Cheney et al 2022 data.xlsx');s=z.read('20067173/SI Table.xlsx')
    assert sha(b)=='deddc341e34e5ce8e8fcb56edd6c5378c9d90816b13d5a79cd03444f8330773f'
    assert sha(s)=='b159af1e540ce4ab1e0935759599cd1c2dc82345a03727e6648b097696fab379'
    for raw,h in [(b,'3b2903a5de2020c95653594e7ffa54e9'),(s,'b773e186cc454cd84771d01c4f5cbd97')]:
        assert hashlib.md5(raw).hexdigest()==h
        with zipfile.ZipFile(io.BytesIO(raw)) as w:assert w.testzip() is None
si=pd.read_excel(io.BytesIO(s),header=None)
# Exact sheet rows, zero-based, verified against literal labels. No source-data repair.
spec=[('Camber','armwing',1,75,100,100),('Camber','handwing',2,86,100,100),
      ('AoA','armwing',4,75,1,1),('AoA','handwing',5,86,1,1),
      ('Stroke-plane angle','all',9,86,1,1),('Frequency','all',10,78,1,1),
      ('Amplitude','all',8,78,1,1),('Area','all',7,43,1,1)]
assert si.iloc[1,0]=='Camber' and si.iloc[4,0]=='Angle of Attack'
assert str(si.iloc[7,1]).strip().lower()=='area' and str(si.iloc[8,1]).strip().lower()=='amplitude'
assert str(si.iloc[9,1]).strip().lower()=='stroke ang.' and str(si.iloc[10,1]).strip().lower()=='frequency'
w=pd.ExcelFile(io.BytesIO(b));D={}
R={'status':'SOURCE_AUDIT_COMPLETE_INDIVIDUAL_AND_COMPARATIVE_GATE_FALSE','input_sha256':sha(p.read_bytes()),'independent_animal_id':False,'skeletal_performance_gate':False,'total_rows':0,'sheets':{},'multiset_overlap':{},'coefficient_replay':[]}
for name in w.sheet_names:
    d=pd.read_excel(w,sheet_name=name).dropna(how='all');d=d.loc[:,~d.columns.str.startswith('Unnamed')]
    assert set(d.Treatment)=={'Control','Botox'} and d.iloc[:,:3].notna().all().all()
    assert np.isfinite(d['q-1']).all() and (d['q-1']>0).all() and np.isfinite(d.iloc[:,2]).all()
    D[name]=d;R['total_rows']+=len(d)
    q0=set(d.loc[d.Treatment=='Control','q-1']);q1=set(d.loc[d.Treatment=='Botox','q-1'])
    R['sheets'][name]={'rows':len(d),'columns':list(d.columns),'treatment_q_levels':[len(q0),len(q1)],'exact_q_overlap':len(q0&q1),'control_q_range':[min(q0),max(q0)],'intervention_q_range':[min(q1),max(q1)],'groups':[]}
    for key,g in d.groupby(['Treatment']+(['Wing'] if 'Wing' in d else [])):
        R['sheets'][name]['groups'].append({'group':list(key) if isinstance(key,tuple) else [key],'rows':len(g),'q_levels':int(g['q-1'].nunique())})
    if 'Wing' in d:
        R['multiset_overlap'][name]={}
        for k,g in d.groupby('Treatment'):
            a=g.loc[g.Wing=='armwing'].iloc[:,1:3].to_numpy();b_=g.loc[g.Wing=='handwing'].iloc[:,1:3].to_numpy()
            ca=Counter(map(tuple,a));cb=Counter(map(tuple,b_));n=sum((ca&cb).values())
            R['multiset_overlap'][name][k]={'arm_rows':len(a),'hand_rows':len(b_),'exact_shared_q_value_rows':n,'ordered_equal':bool(np.array_equal(a,b_))}
for name,wing,i,n,scale,qscale in spec:
    d=D[name] if wing=='all' else D[name].loc[D[name].Wing==wing]
    y=d.iloc[:,2].to_numpy(float)*scale
    x=d['q-1'].to_numpy(float);t=d.Treatment.ne('Control').to_numpy(float)
    A=np.c_[np.ones(len(y)),t,x]
    beta=np.linalg.lstsq(A,y,rcond=None)[0]
    other=np.linalg.solve(A.T@A,A.T@y)
    assert np.max(abs(beta-other))<1e-9
    published_t=float(si.iloc[i,3]);published_q=float(si.iloc[i,2])*qscale
    R['coefficient_replay'].append({'sheet':name,'wing':wing,'source_rows':len(d),'paper_n':n,'replayed_treatment_offset':float(beta[1]),'published_SI_offset':published_t,'difference':float(beta[1]-published_t),'replayed_q_coefficient':float(beta[2]),'published_q_coefficient_scaled':published_q,'q_coefficient_ratio':float(beta[2]/published_q),'response_scale':scale})
R['no_source_row_relabeling']=True
R['interpretation']='Pooled workbook coefficient readback only. No independent animal or exact trial keys, no exact pressure match. Identical numeric pairs across wing groups are flagged, not deleted or reattributed. No inferential model or biological validation.'
(out/'result.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
pd.DataFrame(R['coefficient_replay']).to_csv(out/'coefficient_readback.csv',index=False)
print(json.dumps(R,indent=2,allow_nan=False))
