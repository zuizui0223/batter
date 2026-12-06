"""MD4M2 historical capture-count assignment relative to fixed measured phyllostomid roster."""
import sys, json, hashlib, zipfile, io, itertools
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
ap,tp,mp,out=map(Path,sys.argv[1:5]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def archive(p,h):
    assert sha(p.read_bytes())==h
    z=zipfile.ZipFile(p);assert z.testzip() is None;return z
with archive(ap,'f714450fd6926ee7b8cd63e2796b169dbaadb9b2860c2b2d3f8a6b7170cc49a1') as z:
    b=z.read('ATLANTIC_BATS_2020_comp.xlsx');assert sha(b)=='f12c1adcd44db500c05d04ae0732ec884f067398de973cb1b4483bc0e0a5b10e'
    x=pd.read_excel(io.BytesIO(b),sheet_name='ATLANTIC BATS')
with archive(tp,'c62196b498f0a1d5d8ea6383d7ae368207b5e8ede38954bf7d2266a880c3ce97') as z:
    t=pd.read_csv(z.open('range_traits.csv'));assert len(t)==154 and t.species.is_unique
    b2=z.read('range_traits.csv');trait_hash=sha(b2)
with archive(mp,'aeb6fcabbc81ca837e7d4169c0772e63f06c9c5895a5f088b0c36f0926f5f7d8') as z:
    b=z.read('biotime_v2_metadata_15April25.csv');assert hashlib.md5(b).hexdigest()=='3daed71ed554888309f9f2443a847bea'
    meta=pd.read_csv(io.BytesIO(b),low_memory=False)
    cand=pd.read_csv(z.open('candidate_metadata.csv'))
assert len(meta)==708 and len(cand)==7
assert set(cand.STUDY_ID)=={348,515,516,668,675,731,834}
assert x.shape==(206,141) and x.ID.is_unique and x.ID.eq(x['ID.1']).all() and x.ID.eq(x['ID.2']).all()
assert x.columns[136]=='ID.2'
rawcols=x.columns[32:136].tolist();assert len(rawcols)==104
x['effort']=pd.to_numeric(x.effort_straube_bianconi,errors='coerce')
x['Latitude']=pd.to_numeric(x.Latitude,errors='coerce');x['Longitude']=pd.to_numeric(x.Longitude,errors='coerce')
valid=(x.Precision.eq('Precise')&x.Method.eq('mist nets')&x['Strata_sampling '].eq('U')&x.effort.gt(0)&x.References.notna()&x.Latitude.between(-90,90)&x.Longitude.between(-180,180))
r=x.loc[valid].copy();assert len(r)==95
ph=t.loc[t.family.eq('phyllostomidae')].set_index('species');assert len(ph)==59
cols=[s for s in rawcols if s.replace('.','_').lower() in ph.index];assert len(cols)==23
zz=ph.loc[[s.replace('.','_').lower() for s in cols],'z'].to_numpy(float)
allv=r[rawcols].apply(pd.to_numeric,errors='coerce');v=r[cols].apply(pd.to_numeric,errors='coerce')
assert v.notna().all().all() and (v>=0).all().all() and np.allclose(v,np.rint(v))
assert np.isfinite(zz).all()
proj=Transformer.from_crs(4326,6933,always_xy=True);xx,yy=proj.transform(r.Longitude.to_numpy(),r.Latitude.to_numpy())
# Fixed equal-area 192km coarse blocks, only for dependence sensitivity.
block=np.floor(np.c_[xx,yy]/192000).astype(int)
blocks={tuple(k):i for i,k in enumerate(sorted(set(map(tuple,block))))}
refs={s:i for i,s in enumerate(sorted(r.References.unique()))}
rows=[];audit={'direct_Q_error':0.,'null_enumeration_error':0.,'enumerated_sites':0,'rarefaction_identity_error':0.}
for ii,(i,g) in enumerate(r.iterrows()):
    c=v.loc[i].to_numpy(int);keep=c>0;n=int(keep.sum());N=int(c.sum());c=c[keep];z=zz[keep]
    if n<2:continue
    D=float(2*np.var(z)*n/(n-1));delta=(z[:,None]-z[None,:])**2
    Q=float(c@delta@c/(N*(N-1)));P=float((N*N-c@c)/(N*(N-1)));E=D*P
    if E<=1e-14:continue
    Q2=float(2*(N*(c@(z*z))-(c@z)**2)/(N*(N-1)))
    audit['direct_Q_error']=max(audit['direct_Q_error'],abs(Q-Q2))
    # For a uniform m-record subsample, inclusion of any ordered distinct pair is m(m-1)/N(N-1).
    m0=min(N,30);rare=Q*N*(N-1)*(m0*(m0-1)/(N*(N-1)))/(m0*(m0-1))
    audit['rarefaction_identity_error']=max(audit['rarefaction_identity_error'],abs(rare-Q))
    if n<=7:
        vals=[]
        for p in itertools.permutations(c.tolist()):
            w=np.asarray(p,dtype=float);vals.append(w@delta@w/(N*(N-1)))
        audit['null_enumeration_error']=max(audit['null_enumeration_error'],abs(float(np.mean(vals))-E));audit['enumerated_sites']+=1
    # Coverage is across all taxa actually reported in source, not inferred full community.
    av=allv.loc[i];cov=N/float(av.sum()) if av.notna().all() and av.sum()>0 else np.nan
    rows.append({'site_index':ii,'ref':refs[g.References],'block':blocks[tuple(block[ii])],'community':g.community,'effort_m2h':float(g.effort),
        'N':N,'n':n,'coverage_all_reported':cov,'effort_fields_complete':bool(all(pd.notna(g[k]) for k in ['Nights','hours_per_night','number_of_mistnets'])),
        'faria':str(g.References).startswith('Faria, D. M. 2006.'),'D':D,'P_different':P,'Q':Q,'E_Q':E,'A':Q/E-1,'Q_conditional':Q/P})
d=pd.DataFrame(rows);primary=d.loc[(d.n>=3)&(d.N>=30)].copy()
assert max(audit[k] for k in ['direct_Q_error','null_enumeration_error','rarefaction_identity_error'])<1e-10
assert np.max(abs(d.A-(d.Q_conditional/d.D-1)))<1e-10
metrics=['D','P_different','Q','E_Q','A','Q_conditional']
def summary(g):
    if g.empty:return {'sites':0,'refs':0,'blocks':0}
    m=g.groupby('ref')[metrics].mean();a=m.A
    loo=[float(a.drop(i).mean()) for i in a.index] if len(a)>1 else []
    return {'sites':len(g),'refs':len(m),'blocks':g.block.nunique(),'ref_equal':m.mean().to_dict(),'site_equal':g[metrics].mean().to_dict(),
        'block_equal':g.groupby('block')[metrics].mean().mean().to_dict(),'negative_refs':int((a<0).sum()),'positive_refs':int((a>0).sum()),
        'negative_sites':int((g.A<0).sum()),'median_A':float(g.A.median()),'leave_one_ref_range':[min(loo),max(loo)] if loo else None}
assert len(primary)>=30 and primary.ref.nunique()>=10
largest=primary.ref.value_counts().idxmax();med=float(primary.effort_m2h.median())
sets={'primary':primary,'N100':primary[primary.N>=100],'n4':primary[primary.n>=4],'coverage50':primary[primary.coverage_all_reported>=.5],
      'effort_fields':primary[primary.effort_fields_complete],'all':primary[primary.community=='all'],'leafnosed':primary[primary.community=='leafnosed'],
      'faria_only':primary[primary.faria],'omit_largest_ref':primary[primary.ref!=largest],
      'effort_low':primary[primary.effort_m2h<=med],'effort_high':primary[primary.effort_m2h>med]}
S={k:summary(g) for k,g in sets.items()}
# Center within references having 3 or more distinct effort values. No fitted site independence assumption.
G=primary.groupby('ref').filter(lambda g:len(g)>=3 and g.effort_m2h.nunique()>=3).copy();eff={}
if len(G):
    G['x']=np.log(G.effort_m2h);G['xc']=G.x-G.groupby('ref').x.transform('mean');G['yc']=G.A-G.groupby('ref').A.transform('mean');w=1/G.groupby('ref').A.transform('size')
    def slope(g):
        a=w.loc[g.index];return float((a*g.xc*g.yc).sum()/(a*g.xc*g.xc).sum())
    eff={'sites':len(G),'refs':G.ref.nunique(),'slope':slope(G),'per_ref':{str(k):slope(g) for k,g in G.groupby('ref')}}
    if G.ref.nunique()>1:eff['leave_one_ref_range']=[min(slope(G[G.ref!=k]) for k in G.ref.unique()),max(slope(G[G.ref!=k]) for k in G.ref.unique())]
    eff['adequate_reference_support']=bool(G.ref.nunique()>=5)
R={'status':'HISTORICAL_CAPTURE_ASSIGNMENT_COMPLETE','bioTIME_metadata_studies':708,'bat_candidate_rows':7,'bat_candidate_ids':cand.STUDY_ID.tolist(),
   'modern_candidate_ids':cand.loc[cand.END_YEAR>=2019,'STUDY_ID'].tolist(),'contemporary_GEDI_gate':False,
   'strict_sites':len(r),'strict_refs':r.References.nunique(),'strict_measured_columns':cols,'range_trait_hash':trait_hash,
   'eligible_n3':int((d.n>=3).sum()),'eligible_N30':int((d.N>=30).sum()),'summaries':S,'effort_diagnostic':eff,'median_primary_effort':med,'audit':audit,
   'interpretation':'Historical measured phyllostomid captures only. No current GEDI effect, no actual abundance or altitude calibration.'}
(out/'result.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n');primary.to_csv(out/'site_summary.csv',index=False)
primary.groupby('ref')[metrics+['N','n','effort_m2h']].mean().assign(sites=primary.groupby('ref').size()).reset_index().to_csv(out/'reference_summary.csv',index=False)
pd.DataFrame([{'scenario':k,'sites':v['sites'],'refs':v['refs'],'blocks':v['blocks'],**{m:v.get('ref_equal',{}).get(m) for m in metrics},'negative_refs':v.get('negative_refs'),'positive_refs':v.get('positive_refs'),'site_equal_A':v.get('site_equal',{}).get('A'),'block_equal_A':v.get('block_equal',{}).get('A')} for k,v in S.items()]).to_csv(out/'sensitivity_summary.csv',index=False)
print(json.dumps(R,allow_nan=False))
