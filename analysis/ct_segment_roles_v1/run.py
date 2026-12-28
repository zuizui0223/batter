"""CT-only and source-union segment analysis; no imputation."""
from pathlib import Path
import sys,subprocess
here=Path(__file__).resolve().parent
parent=here.parent/'d5_lower_use_v1'/'run.py'
# Load canonical data preparation + prior fitting helper, preserving exact file scope.
# The #146 prefix expects its own parent, which is correctly in the same analysis root.
exec(compile(parent.read_text().split('# Available-row models and exact guild matching.')[0],str(parent),'exec'))
inputs.append(here.parent/'d5_lower_use_v1'/'run.py')
# Source receipt and independent exact re-extraction.
subprocess.run([sys.executable,str(O/'extract.py')],check=True)
inputs.extend([O/'extract.py',O/'read_xdr.py',R/'database/tables/species_names.csv.gz']+list((O/'inputs').iterdir()))
ct=pd.read_csv(O/'ct_audit.csv').query('eligible').set_index('key')
rb=pd.DataFrame(dict(m3=ann.M3,p3partial=ann.FI3+ann.FII3,d3partial=ann.D3partial,m5=ann.M5,p5=ann.FI5+ann.FII5,d5=ann.D5,radius=ann.FL))
raw_cols=['m3','p3partial','d3partial','m5','p5','d5']
def relative(z,r='radius'):
    q=pd.DataFrame({k:np.log(z[k]/z[r])/L for k in raw_cols+(['d3'] if 'd3' in z else [])})
    q['scale']=np.log(z[r])/L
    return q
def raw_length(z):
    return np.log(z[raw_cols+(['d3'] if 'd3' in z else [])])/L
datasets={'ct':relative(ct),'ct_alt_radius':relative(ct,'radius_alt'),'ct_strict':relative(ct[~ct.artifact_flag]),'rubio':relative(rb),
'ct_raw':raw_length(ct),'rubio_raw':raw_length(rb)}
combine=pd.concat([raw_length(ct)[raw_cols].assign(src='ct'),raw_length(rb)[raw_cols].assign(src='rubio')])
datasets['union_raw']=combine.groupby(level=0)[raw_cols].mean()
a0=datasets['union_raw']; a0['src_ct_only']=((a0.index.isin(ct.index))&(~a0.index.isin(rb.index))).astype(int)
a0['src_both']=((a0.index.isin(ct.index))&(a0.index.isin(rb.index))).astype(int)
ov=ct[raw_cols+['radius']].join(rb[raw_cols+['radius']],lsuffix='_ct',rsuffix='_rubio',how='inner')
for k in raw_cols+['radius']:
    ov[k+'_log_ratio']=np.log(ov[k+'_ct']/ov[k+'_rubio'])
ov.to_csv(O/'ct_rubio_overlap.csv')
print('CT',len(ct),'Rubio',len(rb),'union',len(a0),'overlap',len(ov),flush=True)
pd.concat([v.assign(dataset=k) for k,v in datasets.items()]).rename_axis('key').reset_index().to_csv(O/'ct_traits.csv',index=False)
def panel(h,src,lab):
    q=h.join(U,on='key').join(datasets[src],on='key')
    q=q[q.guild.isin(G)&q.method.isin(['capture','acoustic'])].copy()
    if lab.startswith('allcapture'):q=q[q.method.eq('capture')]
    elif lab.startswith('allacoustic'):q=q[q.method.eq('acoustic')]
    else:q=q[q.family.eq('Phyllostomidae')&q.method.eq('capture')]
    if 'nonfruit' in lab:q=q[q.guild.ne('fruit')]
    if lab=='fruit':q=q[q.guild.eq('fruit')]
    q['block']=q.block0+'|'+q.family
    if not lab.endswith('broad'):q['block']+='|'+q.guild
    q['lower_share']=1-q.center
    return q.reset_index(drop=True)
B=['d3partial','m5','p5']; D=['d3','m5','p5']; SPLIT=['m3','p3partial','m5','p5']; A=['peak','band']; W=['ar','wl']
labs=['within','broad','fruit','nonfruit_within','nonfruit_broad']
for src in ['ct','rubio','ct_raw','rubio_raw','union_raw','ct_alt_radius','ct_strict']:
    raw=src.endswith('_raw')
    base=['mass'] if raw else ['scale']
    for lab in labs:
        h=panel(a,src,lab)
        tests=[('base',B+base),('audio',B+base+A),('geometry',B+base+W),('full',B+base+A+W)]
        if not raw:tests+=[('size',B+base+['mass']),('full_mass',B+base+['mass']+A+W)]
        if src=='union_raw':tests+=[('source_indicator',B+base+['src_ct_only','src_both'])]
        if src in ['ct','ct_raw']:tests+=[('full_d3',D+base),('split_d3',SPLIT+base),('full_d3_controls',D+base+A+W)]
        if src in ['ct_alt_radius','ct_strict','rubio_raw','ct_raw']:tests=[x for x in tests if x[0] in ['base','full','full_d3']]
        for nm,cc in tests:
            pri=src=='ct' and lab=='nonfruit_within' and nm=='base'
            q=fit(h,src,lab,nm,cc,primary=pri,save_rows=True)
            if nm=='full' and src in ['ct','union_raw']:
                fit(q,src,lab,'base',B+base,sample='same_full_rows')
            if nm=='base' and lab in ['within','nonfruit_within'] and src in ['ct','union_raw']:
                broad=q.copy();broad['block']=broad.block0+'|'+broad.family
                fit(broad,src,'broad' if lab=='within' else 'nonfruit_broad',nm,cc,sample='same_within_rows',save_rows=True)
        # Static comparator only for alternative sources; context primary extension for CT and union.
        if src in ['ct','union_raw'] and lab in ['within','nonfruit_within','nonfruit_broad','broad']:
            ge=get_env(h)
            for ee in [['lower'],['upper30']]:
                fit(ge,src,lab,'base',B+base,ee)
                fit(ge,src,lab,'full',B+base+A+W,ee)
        print(src,lab,'done',flush=True)
# Secondary broad all-family measurement-source transfer, never pool capture and acoustics.
for src in ['ct','union_raw']:
    base=['mass'] if src.endswith('_raw') else ['scale']
    for lab in ['allcapture_within','allcapture_nonfruit_within','allacoustic_within']:
        h=panel(a,src,lab)
        for nm,cc in [('base',B+base),('full',B+base+A+W)]:
            fit(h,src,lab,nm,cc,save_rows=True)
# Separate known-effort multilevel ordinal capture endpoints.
for src in ['ct','union_raw']:
    base=['mass'] if src.endswith('_raw') else ['scale']
    for lab in ['within','nonfruit_within','broad']:
        h=panel(d,src,lab)
        for y in ['lower_share','width','spread']:
            fit(h,src,lab,'native_base',B+base,outcome=y)
C=pd.DataFrame(cov);E=pd.DataFrame(eff);E['p_holm']=np.nan
p=E.loc[E.primary&E.term.isin(B)&E.p.notna(),'p'].sort_values()
assert len(p)<=3
E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(3,3-len(p),-1)))
for nm,obj in [('coverage',C),('effects',E),('diagnostics',pd.DataFrame(diag)),('matched_rows',pd.DataFrame(rows0)),('deletions',pd.DataFrame(dels))]:
    obj.to_csv(O/('ct_'+nm+'.csv'),index=False)
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print('PASS',len(C),C.fit.sum(),len(E),flush=True)
