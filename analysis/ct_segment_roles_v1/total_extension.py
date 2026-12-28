"""Post-primary complete total digit length exploratory extension. No component imputation."""
from pathlib import Path
P0=Path(__file__).resolve().parent
exec(compile((P0/'run.py').read_text().split("for src in ['ct','rubio','ct_raw'")[0],str(P0/'run.py'),'exec'))
# Convert #146 complete matched-source triplets from log-relative to raw log length.
old=pairs['triplet']
prior=pd.DataFrame({'t3':old.v3+old.vfa,'t5':old.v5+old.vfa})
new=pd.DataFrame({'t3':np.log(ct.d3)/L,'t5':np.log(ct.d5)/L})
ov=new.join(prior,how='inner',lsuffix='_ct',rsuffix='_previous')
for k in ['t3','t5']:ov[k+'_log_ratio']=(ov[k+'_ct']-ov[k+'_previous'])*L
ov.to_csv(O/'total_source_overlap.csv')
both=pd.concat([prior,new]).groupby(level=0).mean()
both['ct_only']=(both.index.isin(new.index)&~both.index.isin(prior.index)).astype(int)
both['both_sources']=(both.index.isin(new.index)&both.index.isin(prior.index)).astype(int)
datasets={'previous_total':prior,'ct_total':new,'union_total':both}
print('complete total lengths',len(prior),len(new),len(both),'overlap',len(ov),flush=True)
pd.concat([z.assign(dataset=k) for k,z in datasets.items()]).rename_axis('key').reset_index().to_csv(O/'total_traits.csv',index=False)
B=['t3','t5','mass'];F=B+A+W
for src in datasets:
 for lab in ['within','broad','fruit','nonfruit_within','nonfruit_broad','allcapture_nonfruit_within']:
    h=panel(a,src,lab)
    for nm,cc in [('size',B),('audio',B+A),('geometry',B+W),('full',F)]:
        q=fit(h,src,lab,nm,cc,save_rows=True)
        if nm=='full' and src=='union_total':
            fit(q,src,lab,'size',B,sample='same_full_rows')
        if nm=='size' and lab=='nonfruit_within' and src=='union_total':
            broad=q.copy();broad['block']=broad.block0+'|'+broad.family
            fit(broad,src,'nonfruit_broad',nm,cc,sample='same_within_rows',save_rows=True)
    if src=='union_total':
        fit(h,src,lab,'source_indicator',B+['ct_only','both_sources'])
        if lab in ['within','nonfruit_within','nonfruit_broad']:
            z=get_env(h)
            for ee in [['lower'],['upper30']]:
                for nm,cc in [('size',B),('full',F)]:fit(z,src,lab,nm,cc,ee)
    print(src,lab,flush=True)
for src in ['union_total']:
 for lab in ['within','nonfruit_within','broad']:
    h=panel(d,src,lab)
    for y in ['lower_share','width','spread']:
        fit(h,src,lab,'native_size',B,outcome=y)
C=pd.DataFrame(cov);E=pd.DataFrame(eff)
for nm,obj in [('coverage',C),('effects',E),('diagnostics',pd.DataFrame(diag)),('matched_rows',pd.DataFrame(rows0))]:
    obj.to_csv(O/('total_'+nm+'.csv'),index=False)
# The shared preparation receipt includes both prior scripts and all raw CT inputs.
inputs.extend([O/'run.py',O/'total_extension.py'])
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print('PASS',len(C),C.fit.sum(),len(E),flush=True)
