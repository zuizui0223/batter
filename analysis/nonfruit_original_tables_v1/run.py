"""Restore full original capture tables; compare nonfruit guilds with exact previous DB."""
from pathlib import Path
here=Path(__file__).resolve().parent
prior=here.parent/'rare_capture_digit_roles_v1'/'run.py'
# reuse exactly the preparation, effort model, validation and phylogenetic GLS of #151.
code=prior.read_text().split("for cohort in ['nonfruit_within'")[0]
code=code.replace("r=r[r.family.eq('Phyllostomidae')&r.guild.isin(G)].copy()","r=r[r.family.notna()&r.guild.isin(G)].copy()")
code=code.replace('phyllostomid eligible','all-family eligible')
exec(compile(code,str(prior),'exec'))
import re
inputs.append(prior)
old=r.copy()
raw=load('analysis/nonfruit_original_tables_v1/original_tables.csv')
assert raw.groupby('forest').agg(n=('name_original','size'),lo=('lower_n','sum'),hi=('upper_n','sum')).to_dict('index')=={'BDFFP':{'n':51,'lo':539,'hi':397},'RioDoce':{'n':31,'lo':428,'hi':189}}
names=read('species_names')
norm=lambda a:re.sub('[^a-z]+','_',str(a).lower()).strip('_')
names['norm']=names.name_in_source.map(norm)
alias=names.dropna(subset=['accepted_key']).groupby('norm').accepted_key.agg(lambda q:sorted(set(q)))
ss=set(S.index)
review=load('analysis/nonfruit_original_tables_v1/alias_review.csv').set_index('normalized_name')
assert set(review.accepted_key)<=ss
sources={'BDFFP':'A:capture_BDFFP','RioDoce':'A:capture_RioDoce'}
efforts={'BDFFP':(2323.,1075.),'RioDoce':(138240.,34560.)}
# Existing table's names are checked against the restored original spelling.
oldtab=Lr[Lr.source_id.isin(sources.values())&Lr.primary_representation.eq(1)&Lr.tier.eq('A')].copy()
oldtab['norm']=oldtab.name_original.map(norm)
existing=oldtab[['landscape_id','norm','accepted_key']].drop_duplicates()
assert not existing.duplicated(['landscape_id','norm']).any()
lookup=existing.set_index(['landscape_id','norm']).accepted_key
records=[]
for x in raw.itertuples():
    n=norm(x.name_original);k=np.nan;how='unresolved'
    if (x.forest,n) in lookup.index:
        k=lookup.loc[(x.forest,n)];how='existing_source_identity'
    elif n in ss:k=n;how='canonical_exact'
    elif n in alias.index and len(alias[n])==1:k=alias[n][0];how='unique_db_alias'
    # Bernard 2001 p121 spells it correctly; Table 1 has a transposition typo.
    elif n in review.index:k=review.loc[n,'accepted_key'];how='explicit_authority_review'
    lo,hi=efforts[x.forest]
    records.append(dict(forest=x.forest,source_id=sources[x.forest],panel='pooled',name_original=x.name_original,norm=n,key=k,identity=how,lower_n=x.lower_n,upper_n=x.upper_n,lower_e=lo,upper_e=hi))
rr=pd.DataFrame(records)
# Margin match to every prior source row before any model is fitted.
m=oldtab.pivot(index=['landscape_id','norm'],columns='layer',values='count').reset_index().rename(columns={'landscape_id':'forest','lower':'old_lower','upper':'old_upper'})
ck=m.merge(rr,on=['forest','norm'],how='left',validate='one_to_one')
assert len(ck)==37 and ck.lower_n.notna().all()
assert (ck.old_lower==ck.lower_n).all() and (ck.old_upper==ck.upper_n).all()
ck.to_csv(O/'old_row_match.csv',index=False)
rr['is_added_to_db']=~pd.MultiIndex.from_frame(rr[['forest','norm']]).isin(pd.MultiIndex.from_frame(m[['forest','norm']]))
assert rr.is_added_to_db.sum()==45
assert not rr[rr.key.notna()].duplicated(['forest','key']).any()
rr['n']=rr.lower_n+rr.upper_n;rr['offset']=np.log(rr.lower_e/rr.upper_e)
rr['lower_share']=(rr.lower_n/rr.lower_e)/(rr.lower_n/rr.lower_e+rr.upper_n/rr.upper_e)
rr['block0']=rr.forest+'|'+rr.source_id+'|'+rr.panel
rr=rr.join(alltraits,on='key')
rr.to_csv(O/'restored_table_audit.csv',index=False)
rest=rr[rr.key.notna()&rr.family.notna()&rr.guild.isin(G)].copy()
old['is_added_to_db']=False
new=pd.concat([old[~old.source_id.isin(sources.values())],rest],ignore_index=True)
assert not new.duplicated(['block0','key']).any()
new.to_csv(O/'eligible_expanded.csv',index=False)
print('restored',rr.groupby('forest').agg(rows=('name_original','size'),new=('is_added_to_db','sum'),resolved=('key','count')).to_string(),flush=True)
print('old',len(old),'expanded',len(new), 'new matched complete digits and mass',len(rest[rest.is_added_to_db].dropna(subset=base)),flush=True)
# Same response and controls as #151; only source completion and family/guild grouping differ.
def select(h,cohort):
    z=h.copy()
    if cohort=='nonfruit_within':z=z[z.guild.ne('fruit')]
    elif cohort=='nonfruit_crossfamily':z=z[z.guild.ne('fruit')]
    elif cohort=='phyllostomid_nonfruit':z=z[z.guild.ne('fruit')&z.family.eq('Phyllostomidae')]
    elif cohort in G:z=z[z.guild.eq(cohort)]
    elif cohort=='aerial_crossfamily':z=z[z.guild.eq('aerial')]
    elif cohort=='nectar_crossfamily':z=z[z.guild.eq('nectar')]
    elif cohort=='animal_glean_crossfamily':z=z[z.guild.eq('animal_glean')]
    else:raise ValueError(cohort)
    z=z.copy()
    z['block']=z.block0+'|'+z.guild
    if not cohort.endswith('crossfamily'):z['block']+='|'+z.family
    return z
cohorts=['nonfruit_within','phyllostomid_nonfruit','animal_glean','nectar','aerial','omnivore','fruit','nonfruit_crossfamily','aerial_crossfamily','nectar_crossfamily','animal_glean_crossfamily']
for nm,h in [('old',old),('restored',new)]:
    for co in cohorts:
        z=select(h,co)
        for n0 in ([1,10] if nm=='restored' else [1]):
            fit(z,co,'size',base,n0,dataset=nm,primary=nm=='restored' and co=='nonfruit_within' and n0==1,phylo=nm=='restored' and n0==1)
        # Full model and size on exact full rows, no substitute for missing controls.
        if nm=='restored':
            q=fit(z,co,'full',full,1,dataset=nm,phylo=co in ['nonfruit_within','phyllostomid_nonfruit','aerial_crossfamily','animal_glean_crossfamily'])
            fit(q,co,'size',base,1,dataset=nm,sample='same_full_rows')
            if co in ['nonfruit_within','phyllostomid_nonfruit','aerial_crossfamily','animal_glean_crossfamily']:
                fit(z,co,'size',base,1,weight='forest_equal',dataset=nm)
        print(nm,co,'done',flush=True)
C=pd.DataFrame(coverage);E=pd.DataFrame(effects);E['p_holm']=np.nan
p=E.loc[E.primary&E.term.isin(['t3','t5'])&E.p.notna(),'p'].sort_values()
if len(p)==2:E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*[2,1]))
for nm,val in [('coverage',C),('effects',E),('matched_rows',pd.DataFrame(matched)),('deletions',pd.DataFrame(deletions)),('phylo',pd.DataFrame(phy))]:val.to_csv(O/(nm+'.csv'),index=False)
inputs.extend([O/'run.py',O/'PLAN.md'])
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print(C[['cohort','model','threshold','weight','sample','dataset','rows','forests','species','captures','fit','complete_deletions','status']].to_string(index=False))
print(E[E.primary].to_string(index=False))
print('PASS',len(C),C.fit.sum(),len(E),flush=True)
