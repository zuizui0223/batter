"""D5-only extension of #144, direct morphology only; plan committed before fitting."""
from pathlib import Path
here=Path(__file__).resolve().parent
parent=here.parent/'digit_functional_roles_v2'/'run.py'
# Execute shared data preparation, FE/GLS implementation, and synthetic test only.
exec(compile(parent.read_text().split('# Main all-forest position and structural response:')[0],str(parent),'exec'))
inputs.append(parent)
ann=load('analysis/complete_v1/inputs/rubio2014_annex1.csv').set_index('species')
assert len(ann)==24 and np.allclose(ann.D5,ann.M5+ann.FI5+ann.FII5)
assert np.allclose(ann.D3partial,ann.M3+ann.FI3+ann.FII3)
rb=V[V.source.eq('Rubio 2014, annex 1')&V.estimated.eq(0)]
alias=rb[['name_original','accepted_key']].drop_duplicates().set_index('name_original').accepted_key
assert alias.index.is_unique and set(ann.index)==set(alias.index)
ann.index=ann.index.map(alias)
rp=rb.pivot(index='accepted_key',columns='trait',values='value')
assert set(ann.index)==set(rp.index)
for col,trait in [('FL','forearm_mm'),('D5','digit5_mm'),('D3partial','digit3_without_last_phalanx_mm')]:
    assert np.allclose(ann[col],rp[trait].reindex(ann.index))
    assert np.allclose(ann.n,rb[rb.trait.eq(trait)].set_index('accepted_key').n.reindex(ann.index))
# Source pair gate; identical specimen, mm, actual nonestimated value. No Dietz midranges/Roemer.
approved=r'Castillo-Figueroa 2020|Husson 1962|Byamungu et al. 2021|EuroBaTrait.*CACCHI|Rubio 2014, annex 1'
f=['digit5_mm','forearm_mm']
xx=V[V.source.str.contains(approved,regex=True,na=False)&V.trait.isin(f)&V.estimated.eq(0)&V.accepted_key.notna()&V.unit.eq('mm')&V.value.gt(0)&~V.life_stage.fillna('').str.contains('subadult|juvenile',case=False)].copy()
xx=xx[~((xx.accepted_key=='molossops_temminckii')&xx.source.str.contains('Castillo'))&~xx.note.fillna('').str.startswith('hold')&~xx.note.fillna('').str.contains('mean of min and max|full_range',case=False)]
xx['specimen']=xx.specimen.fillna('source_summary')
pair=xx.pivot_table(index=idx,columns='trait',values='value',aggfunc='mean').dropna(subset=f)
nn=xx.pivot_table(index=idx,columns='trait',values='n',aggfunc='min').reindex(pair.index)
pair['min_n']=nn.reindex(columns=f).min(axis=1,skipna=False);pair=pair.reset_index()
assert len(pair[pair.source.eq('Rubio 2014, annex 1')])==24
pair.to_csv(O/'source_pairs.csv',index=False)
L=np.log(1.1)
def pair_agg(z):
    out=z.assign(ld5=np.log(z.digit5_mm),lfa=np.log(z.forearm_mm)).groupby(['accepted_key','source'])[['ld5','lfa']].mean().groupby('accepted_key').mean()
    return pd.DataFrame({'v5':(out.ld5-out.lfa)/L,'vfa':out.lfa/L})
pairs={'expanded':pair_agg(pair),'no_rubio':pair_agg(pair[~pair.source.str.contains('Rubio')]),
       'rubio':pair_agg(pair[pair.source.str.contains('Rubio')])}
mm=m[m.source.str.contains(approved,regex=True,na=False)&~m.source.str.contains('Rubio')].copy()
# Match complete triplets to measured pair eligibility exactly.
mm=mm.merge(pair[idx],on=idx,how='inner')
tmp=agg(mm);pairs['triplet']=tmp.rename(columns={'d3':'v3','d5':'v5','fa':'vfa'})/L
rp5=pairs['rubio'].join(pd.DataFrame({'m5':np.log(ann.M5/ann.FL)/L,'p5':np.log((ann.FI5+ann.FII5)/ann.FL)/L,'v3partial':np.log(ann.D3partial/ann.FL)/L}))
pairs['rubio']=rp5
tt=pd.concat([z.assign(dataset=k) for k,z in pairs.items()]).rename_axis('key').reset_index()
tt.to_csv(O/'d5_traits.csv',index=False)
ov=pairs['no_rubio'].join(pairs['rubio'][['v5','vfa']],how='inner',lsuffix='_other',rsuffix='_rubio')
ov.assign(delta_log10pct=ov.v5_rubio-ov.v5_other).to_csv(O/'source_overlap.csv')
print('source pairs',pair.groupby('source').agg(groups=('accepted_key','size'),species=('accepted_key','nunique')).to_string(),flush=True)
print('species', {k:len(z) for k,z in pairs.items()},'new', sorted(set(pairs['expanded'].index)-set(pairs['no_rubio'].index)),flush=True)
def panel(h,src,lab):
    q=h.join(U,on='key').join(pairs[src],on='key')
    q=q[q.guild.isin(G)&q.family.eq('Phyllostomidae')&q.method.eq('capture')].copy()
    if lab=='fruit':q=q[q.guild.eq('fruit')]
    if lab.startswith('nonfruit'):q=q[q.guild.ne('fruit')]
    q['block']=q.block0+'|'+q.family
    if lab in ['within','fruit','nonfruit_within']:q['block']+='|'+q.guild
    q['lower_share']=1-q.center
    return q.reset_index(drop=True)
cov=[];eff=[];diag=[];dels=[];rows0=[]
BASIC=['v5','vfa']; SIZE=BASIC+['mass']; AUDIO=SIZE+['peak','band']; GEO=SIZE+['ar','wl']; ALL=AUDIO+['ar','wl']
def fit(h,src,lab,model,cols,ee=(),outcome='lower_share',sample='available',primary=False,save_rows=False):
    ee=list(ee)
    q=prep(h,cols,outcome,ix,ee)
    ts=terms_for(cols,ee)
    row=dict(dataset=src,cohort=lab,model=model,sample=sample,outcome=outcome,env='+'.join(ee) or 'static',primary=primary,rows=len(q),forests=q.forest.nunique(),species=q.key.nunique(),blocks=q.block.nunique(),dims=0,fit=False,converged=False,complete_deletions=False)
    cov.append(row)
    if row['forests']<4 or row['species']<max(10,len(ts)+3):return q
    ds=design(q,cols,outcome,ix,K,ee)
    if ds is None:return q
    X,Y,H=ds;row['dims']=len(Y)
    g=gls(ds)
    if g is None:return q
    b,se,ratios,conv,VV,C=g;row.update(fit=True,converged=conv)
    jjse=[];ex=[]
    for axis in ['forest','key']:
        vals=[]
        for k in sorted(q[axis].unique()):
            r=prep(q[q[axis]!=k],cols,outcome,ix,ee)
            z=gls(design(r,cols,outcome,ix,K,ee,min_df=2),ratios)
            if z is not None:
                vals.append(z[0])
                if primary:
                    for term,beta in zip(ts,z[0]):dels.append(dict(**row,axis=axis,deleted=k,term=term,beta=beta))
        if len(vals)==q[axis].nunique() and len(vals)>=3:
            z=np.asarray(vals);jjse.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)));ex.append([z.min(0),z.max(0)])
        else:jjse.append(np.repeat(np.nan,len(ts)));ex.append([np.repeat(np.nan,len(ts))]*2)
    row['complete_deletions']=bool(np.isfinite(jjse).all())
    err=np.maximum.reduce([se]+jjse) if conv else np.repeat(np.nan,len(ts));df=min(row['forests'],row['species'])-1
    ci=t.ppf(.975,df)*err; p=np.where(err>0,2*t.sf(abs(b/err),df),np.nan)
    z=X/np.linalg.norm(X,axis=0);vif=np.diag(np.linalg.inv(z.T@z))
    residual=loss(X,Y,C);null=loss(X[:,:0],Y,C)
    diag.append(dict(**row,condition=np.linalg.cond(z),max_vif=vif.max(),vif_json=json.dumps(dict(zip(ts,vif))),full_R2=1-residual/null))
    for i,term in enumerate(ts):
        reduced=loss(np.delete(X,i,axis=1),Y,C)
        eff.append(dict(**row,term=term,beta=b[i],lo=b[i]-ci[i],hi=b[i]+ci[i],p=p[i],se_model=se[i],se_forest=jjse[0][i],se_species=jjse[1][i],forest_min=ex[0][0][i],forest_max=ex[0][1][i],species_min=ex[1][0][i],species_max=ex[1][1][i],partial_R2=(reduced-residual)/reduced,variance_iid=ratios[0],variance_phy=ratios[1]))
    if save_rows or primary:
        for r in q.itertuples():rows0.append(dict(**row,forest=r.forest,block=r.block,key=r.key,n=r.n))
    if primary:
        # Exact complement of response under unchanged design + covariance.
        rr=q.copy();rr['_opposite']=1-rr[outcome]
        rev=gls(design(rr,cols,'_opposite',ix,K,ee),ratios)
        assert np.allclose(b,-rev[0],atol=1e-9)
    return q
# Available-row models and exact guild matching.
for lab in ['within','broad','fruit','nonfruit_within','nonfruit_broad']:
    for ee in [[],['lower'],['upper30']]:
        x0=panel(a,'expanded',lab);x0=get_env(x0) if ee else x0
        for nm,cc in [('fa',BASIC),('mass_only',['v5','mass']),('size',SIZE),('audio',AUDIO),('geometry',GEO),('full',ALL)]:
            pri=(lab=='within' and nm=='fa' and ee in [[],['lower']])
            q=fit(x0,'expanded',lab,nm,cc,ee,primary=pri)
            if lab=='within' and nm in ['fa','full']:
                broad=q.copy();broad['block']=broad.block0+'|'+broad.family
                fit(broad,'expanded','broad',nm,cc,ee,sample='same_within_rows',save_rows=True)
            if nm=='full' and lab in ['within','broad']:
                for n1,c1 in [('fa',BASIC),('size',SIZE),('audio',AUDIO),('geometry',GEO),('all_FA',[c for c in ALL if c!='mass']),('all_mass',[c for c in ALL if c!='vfa'])]:
                    fit(q,'expanded',lab,n1,c1,ee,sample='same_full_rows')
        print('expanded',lab,ee or 'static',flush=True)
# Sensitivity of source and threshold; direct D3 test on exact triplet rows.
for lab in ['within','broad','nonfruit_broad']:
    for ee in [[],['lower'],['upper30']]:
        for src in ['no_rubio','rubio','triplet']:
            h=panel(a,src,lab);h=get_env(h) if ee else h
            for nm,cc in [('fa',BASIC),('size',SIZE),('full',ALL)]:
                if src=='triplet':
                    q=prep(h,cc+['v3'],'lower_share',ix,ee)
                    fit(q,src,lab,nm,cc,ee,sample='same_triplet_rows')
                    fit(q,src,lab,nm+'_plus_d3',cc+['v3'],ee,sample='same_triplet_rows')
                else:fit(h,src,lab,nm,cc,ee)
        z=panel(a,'expanded',lab);z=get_env(z) if ee else z
        for n0 in ['n20','no_BDFFP']:
            h=z[z.n.ge(20)] if n0=='n20' else z[z.forest.ne('BDFFP')]
            fit(h,'expanded',lab,'fa',BASIC,ee,sample=n0)
        print('sensitivity',lab,ee or 'static',flush=True)
# Rubio segmentation on identical rows; partial D3 only.
for lab in ['within','broad','fruit','nonfruit_broad']:
    for ee in [[],['lower']]:
        h=panel(a,'rubio',lab);h=get_env(h) if ee else h
        for nm,ctrl in [('fa',['vfa']),('size',['vfa','mass']),('audio',['vfa','mass','peak','band'])]:
            q=prep(h,['m5','p5','v5','v3partial']+ctrl,'lower_share',ix,ee)
            for n0,cc in [('extent',['v5']),('extent_partial3',['v5','v3partial']),('segments',['m5','p5']),('segments_partial3',['m5','p5','v3partial'])]:
                fit(q,'rubio',lab,nm+'_'+n0,cc+ctrl,ee,sample='same_segment_rows',save_rows=(nm=='fa' and n0=='segments_partial3'))
        print('segments',lab,ee or 'static',flush=True)
# Independent ordinal endpoints from effort-native multilayer subset (not binary).
for lab in ['within','broad','fruit','nonfruit_broad']:
    for src in ['expanded','rubio']:
        h=panel(d,src,lab)
        for y in ['lower_share','width','spread']:
            for nm,cc in [('fa',BASIC),('full',ALL)]:
                fit(h,src,lab,'native_'+nm,cc,outcome=y)
C=pd.DataFrame(cov);E=pd.DataFrame(eff);E['p_holm']=np.nan
p=E.loc[E.primary&E.term.str.split('@').str[0].eq('v5')&E.p.notna(),'p'].sort_values()
assert len(p)<=2
E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(2,2-len(p),-1)))
C.to_csv(O/'d5_coverage.csv',index=False);E.to_csv(O/'d5_effects.csv',index=False)
pd.DataFrame(diag).to_csv(O/'d5_diagnostics.csv',index=False);pd.DataFrame(dels).to_csv(O/'d5_deletions.csv',index=False);pd.DataFrame(rows0).to_csv(O/'d5_matched_rows.csv',index=False)
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print(E[E.primary][['cohort','env','rows','forests','species','term','beta','lo','hi','p_holm']].to_string(index=False))
print('PASS: same-source measured pairs, complete Rubio component sums, actual partial D3 only, synthetic design and exact complement')
