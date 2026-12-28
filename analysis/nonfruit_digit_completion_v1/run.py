"""Source-only completion of missing measured total digits; frozen #153 ecological rows."""
from pathlib import Path
home=Path(__file__).resolve().parent
parent=home.parent/'rare_capture_digit_roles_v1'/'run.py'
exec(compile(parent.read_text().split("for cohort in ['nonfruit_within'")[0],str(parent),'exec'))
inputs.append(parent)
# Parent outputs are compressed tracked artifacts. Do not rebuild or mutate their copy.
h=load('analysis/nonfruit_original_tables_v1/eligible_expanded.csv.gz')
old=h.copy()
assert len(h)==559 and not h.duplicated(['block0','key']).any()
v=load('analysis/nonfruit_digit_completion_v1/measurements.csv')
assert not v.duplicated(['source','sample','key']).any()
components=['m3','p31','p32','p33','m5','p51','p52']
assert (v[components].dropna()>=0).all().all()
assert v.loc[v.p33.eq(0),'key'].tolist()==['eonycteris_spelaea']
v['d3_mm']=v.d3_direct.fillna(v[['m3','p31','p32','p33']].sum(axis=1,min_count=4))
v['d5_mm']=v.d5_direct.fillna(v[['m5','p51','p52']].sum(axis=1,min_count=3))
assert v[['d3_mm','d5_mm','fa_mm']].gt(0).all().all()
assert v.d3_direct.notna().eq(v.d5_direct.notna()).all()
L=np.log(1.1)
v['t3']=np.log(v.d3_mm)/L;v['t5']=np.log(v.d5_mm)/L
v.to_csv(O/'measurement_totals.csv',index=False)
def overlay(q,tag):
    w=v[v.decision.eq('primary')].copy()
    if tag=='strict_adult':w=w[w.life_stage.isin(['adult','reproductive'])]
    elif tag=='uncertain':w=pd.concat([w,v[v.decision.eq('uncertain')]])
    elif tag=='alternate':w=pd.concat([w[w.key.ne('lophostoma_silvicola')],v[v.decision.eq('alternative')]])
    if tag.startswith('drop_'):w=w[w.key.ne(tag[5:])]
    a1=w.groupby(['key','source'])[['t3','t5']].mean().groupby('key').mean()
    mask=q.key.isin(a1.index)
    assert q.loc[mask,['t3','t5']].isna().all().all()
    assert set(a1.index)<=set(q.key)
    b=q.copy()
    b.loc[mask,'t3']=q.loc[mask,'key'].map(a1.t3)
    b.loc[mask,'t5']=q.loc[mask,'key'].map(a1.t5)
    return b,a1
q,ov=overlay(h,'primary')
assert len(ov)==6
newrows=q.t3.notna()&h.t3.isna()
assert q.loc[newrows,'key'].nunique()==6
assert q.drop(columns=['t3','t5']).equals(h.drop(columns=['t3','t5']))
assert q.loc[~newrows,['t3','t5']].equals(h.loc[~newrows,['t3','t5']])
a=[]
for k,kk in h.groupby('key'):
    if kk.guild.iloc[0] not in ['animal_glean','nectar']:continue
    j=q[q.key.eq(k)]
    a.append(dict(key=k,guild=kk.guild.iloc[0],family=kk.family.iloc[0],rows=len(kk),forests=kk.forest.nunique(),captures=int(kk.n.sum()),old_complete=kk[base].notna().all(axis=1).all(),new_complete=j[base].notna().all(axis=1).all(),new_D3_mm=np.exp(j.t3.iloc[0]*L) if k in ov.index else np.nan,new_D5_mm=np.exp(j.t5.iloc[0]*L) if k in ov.index else np.nan))
pd.DataFrame(a).to_csv(O/'target_audit.csv',index=False)
q.to_csv(O/'eligible_completed.csv.gz',index=False,compression={'method':'gzip','mtime':0})
def select(h,co):
    z=h.copy()
    if co.startswith('nonfruit'):z=z[z.guild.ne('fruit')]
    elif co=='phyllostomid_nonfruit':z=z[z.guild.ne('fruit')&z.family.eq('Phyllostomidae')]
    elif co.startswith('target'):z=z[z.guild.isin(['animal_glean','nectar'])]
    elif co.removesuffix('_crossfamily') in G:z=z[z.guild.eq(co.removesuffix('_crossfamily'))]
    else:raise ValueError(co)
    z=z.copy();z['block']=z.block0+'|'+z.guild
    if not co.endswith('crossfamily'):z['block']+='|'+z.family
    return z
# Confirm old #153 exact numerical replay, then rerun with recovered measured traits.
cos=['nonfruit_within','phyllostomid_nonfruit','animal_glean','nectar','aerial','fruit','target','nonfruit_crossfamily','animal_glean_crossfamily','nectar_crossfamily','target_crossfamily']
for tag,hh in [('old',h),('completed',q)]:
    for co in cos:
        z=select(hh,co)
        # Baseline and primary thresholds. Full-control estimand only among all known covariates.
        fit(z,co,'size',base,1,dataset=tag,primary=tag=='completed' and co=='nonfruit_within',phylo=tag=='completed')
        if tag=='completed':
            fit(z,co,'size',base,10,dataset=tag)
            w=fit(z,co,'full',full,1,dataset=tag,phylo=True)
            fit(w,co,'size',base,1,dataset=tag,sample='same_full_rows')
            if co in ['nonfruit_within','animal_glean','nectar','target']:
                fit(z,co,'size',base,1,weight='forest_equal',dataset=tag)
        print(tag,co,'done',flush=True)
for tag in ['strict_adult','uncertain','alternate']+['drop_'+k for k in ov.index]:
    w,_=overlay(h,tag)
    for co in ['nonfruit_within','animal_glean','nectar','target']:
        fit(select(w,co),co,'size',base,1,dataset=tag,phylo=False)
    print(tag,'done',flush=True)
# Direct slope contrast, not difference in subgroup significance. Interactions by binary nonfruit.
# Both guilds are permitted their own mass slope; block FE includes both family and guild.
for tag,hh in [('old',h),('completed',q)]:
    z=hh.copy();z['block']=z.block0+'|'+z.guild+'|'+z.family
    for c in base:z[c+'_xnonfruit']=(z[c]-z[c].mean())*z.guild.ne('fruit')
    fit(z,'fruit_nonfruit_interaction','size',base+[c+'_xnonfruit' for c in base],1,dataset=tag,phylo=tag=='completed')
C=pd.DataFrame(coverage);E=pd.DataFrame(effects);E['p_holm']=np.nan
p=E.loc[E.primary&E.term.isin(['t3','t5'])&E.p.notna(),'p'].sort_values()
if len(p)==2:E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*[2,1]))
for nm,val in [('coverage',C),('effects',E),('matched_rows',pd.DataFrame(matched)),('deletions',pd.DataFrame(deletions)),('phylo',pd.DataFrame(phy))]:
    val.to_csv(O/(nm+('.csv.gz' if nm=='matched_rows' else '.csv')),index=False,compression={'method':'gzip','mtime':0} if nm=='matched_rows' else None)
inputs.extend([O/'run.py',O/'PLAN.md',O/'SOURCE.md'])
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print(C[['cohort','model','threshold','weight','sample','dataset','rows','forests','species','captures','fit','complete_deletions','status']].to_string(index=False))
print(E[E.primary].to_string(index=False))
print('PASS',len(C),C.fit.sum(),len(E),flush=True)
