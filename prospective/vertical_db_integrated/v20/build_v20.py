"""Normalize v19 public community sources without interpreting activity as abundance/height."""
import hashlib,json,pathlib,sqlite3,shutil,sys
import numpy as np,pandas as pd
base,source,out=map(pathlib.Path,sys.argv[1:4]);out.parent.mkdir(parents=True,exist_ok=True);assert base.resolve()!=out.resolve()
shutil.copy2(base,out)
root=pathlib.Path(__file__).parent
def hashfile(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def checked(p,sha): assert hashfile(p)==sha,p;return p
def read(c,sheet):
    rows=c.execute("select row_number,row_json from int_community_raw_rows_v19 where record_id='7740421' and sheet=? order by row_number",(sheet,))
    return pd.DataFrame([dict(source_row=n,**json.loads(j)) for n,j in rows])
def table(c,df,name):
    df.to_sql(name,c,index=False,if_exists='fail')
def normkey(s):return s.lower().replace(' ','_').strip()
with sqlite3.connect(out) as c:
    # Verify original source hashes, including correctly delimited Cansiglio file.
    checked(source/'7740421/SAFE_data_archive_Yoh2.xlsx','0c874b45b265d326c9cff12db30f96fa6cbf5f19cbfe24530a64bc72fcf25da2')
    p=checked(source/'21808015/Databats_Cansiglio.csv','36b900a100d02d39560e572970dac59c8d375392de63a9ccf1134ba8742daf8a')
    checked(source/'4020697/SAFE_archive_LiDAR_Swinfield.xlsx','0703bb943736fe016e391345833170c0a6aa104fb3e6ad45b174d0f338049c32')
    d=read(c,'MasterData')
    assert d.iloc[8]['Taxa.2']=='FINAL_ID'
    d=d[d.field_type.str.fullmatch(r'\d+')].copy()
    d=d.rename(columns={'field_type':'source_id','Location':'location','Date':'date','Time':'time','Taxa':'auto_id','Numeric':'confidence','Categorical':'threshold','Taxa.1':'manual_id','Taxa.2':'phonic_code','Categorical.1':'habitat','Numeric.1':'forest_extent','Numeric.2':'canopy_height_m','Numeric.3':'canopy_shape','Numeric.4':'ruggedness'})
    cols=['forest_extent','canopy_height_m','canopy_shape','ruggedness']
    for k in ['confidence']+cols:d[k]=pd.to_numeric(d[k].replace({'NA':None,'':None}),errors='raise')
    d.date=pd.to_datetime(d.date,errors='raise').dt.strftime('%Y-%m-%d')
    assert len(d)==134920 and d.source_id.is_unique and d.phonic_code.nunique()==21
    assert d[['location','date','phonic_code','habitat']].ne('').all().all()
    t=read(c,'Taxa').rename(columns={'Name':'phonic_code','Taxon name':'taxon_original','Taxon type':'identification_level'})
    assert t.phonic_code.is_unique
    m=pd.read_sql_query('select mdd_key,id,extinct from int_mdd_chiroptera_species_v11',c)
    ids=m[m.extinct.eq(0)].set_index('mdd_key').id
    alerts=pd.read_sql_query('select concept_key,current_key from int_species_current where alert is not null',c)
    blocked=set(alerts.concept_key)|set(alerts.current_key)
    t['mdd_key']=t.taxon_original.map(normkey)
    t['mdd_id']=t.mdd_key.map(ids).where(t.identification_level.eq('Species')&~t.mdd_key.isin(blocked))
    t['mapping_status']=np.where(t.identification_level.ne('Species'),'phonic_group_no_species_assignment',np.where(t.mdd_id.notna(),'exact_mdd_name_unalerted','unresolved_name'))
    assert set(d.phonic_code)<=set(t.phonic_code)
    d=d.merge(t[['phonic_code','mdd_id','mapping_status']],on='phonic_code',validate='m:1')
    d['scope']='source archive acoustic classified event, not abundance or vertical detection; published subset unresolved'
    table(c,d,'int_yoh_acoustic_event_v20');table(c,t,'int_yoh_phonic_taxon_v20')
    loc=read(c,'Locations').rename(columns={'Location name':'location'})
    assert loc.location.is_unique
    table(c,loc,'int_yoh_location_v20')
    g=d.groupby(['location','date','habitat','phonic_code'],dropna=False).size().rename('archived_events').reset_index()
    assert g.archived_events.sum()==len(d)
    table(c,g,'int_yoh_site_date_phonic_v20')
    cov=d.groupby('location')[cols+['habitat']].nunique(dropna=False)
    conflict=cov.gt(1).any(axis=1)
    stable=d.groupby('location')[cols].first().join(d.groupby('location').habitat.first())
    stable['covariate_conflict']=conflict.astype(int)
    stable=stable.reset_index()
    table(c,stable,'int_yoh_site_covariates_v20')
    # Separate original publication counts; no forcing archive and publication to agree.
    pub=pd.read_csv(root/'yoh_published_table1.csv')
    pub=pub.melt(id_vars='phonic_code',var_name='habitat_pub',value_name='published_passes')
    pub['detector_nights']=pub.habitat_pub.map({'old_growth':23,'logged':36,'heavily_logged':73,'plantation':12})
    pub['detector_sites']=pub.habitat_pub.map({'old_growth':8,'logged':12,'heavily_logged':23,'plantation':4})
    pub['doi']='10.1111/1365-2664.14398';pub['table']='Table 1'
    table(c,pub,'int_yoh_publication_table1_v20')
    # Cansiglio: correct delimiter; all raw rows preserved; invalid treatments and exact duplicate candidates flagged.
    it=pd.read_csv(p,sep=';',dtype=str,keep_default_na=False)
    assert it.shape==(64275,19) and it.SPECIES.nunique()==29
    it['duplicate_candidate']=it.duplicated(keep=False).astype(int)
    it['treatment_valid']=it.TREATMENT.isin(['GAP','P1','P2','control']).astype(int)
    it['source_row']=np.arange(len(it))+2
    it['scope']='raw call-classification record; not bat abundance; no height'
    table(c,it,'int_cansiglio_acoustic_event_v20')
    itg=it[it.treatment_valid.eq(1)].groupby(['SITE','DATE','TREATMENT','SPECIES']).size().rename('archived_events').reset_index()
    table(c,itg,'int_cansiglio_site_date_phonic_v20')
    # Audit comparison: raw composition within observed positive sites, not absolute abundance.
    # Leave-location-out; stable covariates only, alpha fixed a priori for this diagnostic.
    counts=d.groupby(['location','phonic_code']).size().unstack(fill_value=0)
    X=stable.set_index('location').loc[counts.index]
    good=X.covariate_conflict.eq(0)&X[cols].notna().all(axis=1)
    counts=counts.loc[good];X=X.loc[good,cols]
    y=(counts.to_numpy()+0.5); y=y/y.sum(axis=1,keepdims=True)
    z=np.log(y);z-=z.mean(axis=1,keepdims=True)
    arr=X.to_numpy(float);n=len(arr);rec=[]
    def softmax(v):
        v=np.exp(v-v.max());return v/v.sum()
    for i in range(n):
        tr=np.arange(n)!=i
        mu=arr[tr].mean(axis=0);sd=arr[tr].std(axis=0);sd[sd==0]=1
        a=(arr[tr]-mu)/sd;b=(arr[i]-mu)/sd
        center=z[tr].mean(axis=0)
        coef=np.linalg.solve(a.T@a+10*np.eye(a.shape[1]),a.T@(z[tr]-center))
        for model,pred in [('composition_baseline',softmax(center)),('structure_ridge',softmax(center+b@coef))]:
            rec.append(dict(location=X.index[i],model=model,bray_curtis=float(np.abs(pred-y[i]).sum()/2),cross_entropy=float(-np.sum(y[i]*np.log(pred)))))
    cv=pd.DataFrame(rec);table(c,cv,'int_yoh_site_holdout_diagnostic_v20')
    metrics=cv.groupby('model')[['bray_curtis','cross_entropy']].mean().to_dict('index')
    assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
    assert c.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
    receipt=dict(yoh_archive_events=len(d),yoh_archive_sites=d.location.nunique(),yoh_observed_site_dates=d[['location','date']].drop_duplicates().shape[0],yoh_phonic_groups=d.phonic_code.nunique(),yoh_exact_mdd_species=int(d.mdd_id.nunique()),yoh_species_assigned_events=int(d.mdd_id.notna().sum()),yoh_site_date_phonic_rows=len(g),yoh_stable_covariate_sites=int(good.sum()),yoh_pub_table_sum=int(pub.published_passes.sum()),yoh_pub_text_total=105576,yoh_pub_status='archive and printed table differ from text; no validated archive subset',cansiglio_rows=len(it),cansiglio_sites=it.SITE.nunique(),cansiglio_codes=it.SPECIES.nunique(),cansiglio_unknown_treatment_rows=int((it.treatment_valid==0).sum()),cansiglio_exact_duplicates_beyond_first=int(it.iloc[:,:19].duplicated().sum()),cansiglio_site_date_phonic_rows=len(itg),site_cv_diagnostic=metrics,tier_A_forests=31,new_formal_forests=0)
    (out.parent/'result_v20.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))
