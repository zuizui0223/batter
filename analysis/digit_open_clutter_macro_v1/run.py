"""Open/clutter evidence domains: direct observed use, coded habitat, GEDI density gradient."""
from pathlib import Path
src=Path(__file__).resolve().parent.parent/'wing_geometry_niche_center_plasticity_v1/run.py'
exec(compile(src.read_text().split("F=['finger','ar','wl','mass','peak','band']; focal")[0],str(src),'exec'))
from scipy.stats import rankdata
B=pd.read_csv(R/'analysis/digit_specific_gedi_spacing_v1/traits_direct.csv',index_col='accepted_key')
B=B[['d3_rel','d5_rel','fa']].rename(columns={'d3_rel':'d3rel','d5_rel':'d5rel','fa':'fa_direct'})/np.log(1.1)
H=U.join(Z).join(B)
F=['d3rel','d5rel','fa_direct','mass','peak','band'];FW=F+['ar','wl']
a=a.join(B,on='key');d=d.join(B,on='key')
coverage=[];effects=[];nested=[];cohorts=[]
def prep(h,terms,mode):
    q=h.dropna(subset=terms+['center']).copy()
    while True:
        n=len(q);q=q[q.groupby('block').key.transform('nunique')>=2]
        if mode=='GEDI':q=q[q.groupby('key').forest.transform('nunique')>=2]
        if len(q)==n:return q.reset_index(drop=True)
def design0(q,terms,mode,phy=False):
    if not len(q):return None
    if phy:
        dd=phy_design(q,terms,'center',ix,K)
        return None if dd is None or dd[1]@dd[1]<1e-12 else dd
    w=1/np.sqrt(q.groupby('forest').key.transform('size').to_numpy(float))
    D=pd.get_dummies(q.block,dtype=float).to_numpy()
    if mode=='GEDI':D=np.c_[D,pd.get_dummies(q.key,dtype=float)]
    D*=w[:,None];N=np.c_[q[terms].to_numpy(),q.center.to_numpy()]*w[:,None]
    b,_,rank,_=np.linalg.lstsq(D,N,rcond=1e-10);r=N-D@b;X,Y=r[:,:-1],r[:,-1]
    if len(q)-rank-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms) or Y@Y<1e-12:return None
    return X,Y
def analyze(h,mode,sample,guild,method,cols=F,envs=(),primary=False,phy=False,rank_outcome=False):
    h=h.copy();terms=cols.copy() if mode!='GEDI' else []
    for e in envs:
        for c in cols:
            k=c+'@'+e;h[k]=h[c]*h[e];terms.append(k)
    if phy:h=h[h.key.isin(ix)]
    q=prep(h,terms,mode)
    if rank_outcome:
        q['center']=q.groupby('block').center.transform(lambda s:(rankdata(s)-1)/(len(s)-1)-.5)
    ns=q.key.nunique();nf=q.forest.nunique()
    row=dict(mode=mode,sample=sample,guild=guild,method=method,env='+'.join(envs) or 'none',model='+'.join(cols),phy=phy,primary=primary,raw_rows=len(h),rows=len(q),forests=nf,species=ns,blocks=q.block.nunique(),fit=False,complete_deletions=False)
    coverage.append(row)
    if nf<(2 if mode=='coded' else 3) or ns<10 or (mode=='coded' and q.center.nunique()<2):return q
    des=design0(q,terms,mode,phy)
    if des is None:return q
    rr=None;se_model=None
    if phy:
        sol=phy_solve(des)
        if sol is None:return q
        b,se_model,rr,conv=sol
        if not conv:return q
    else:
        X,Y=des;b=np.linalg.lstsq(X,Y,rcond=None)[0]
    row['fit']=True
    M=np.eye(len(terms));contrast=np.zeros(len(terms));contrast[0]=1;contrast[1]=-1;ext=np.zeros(len(terms));ext[:2]=1
    M=np.vstack([M,contrast,contrast/2,ext]);names=terms+['D3_minus_D5','ratio_rotation','extent_rotation'];b=M@b
    if phy:se_model=np.abs(M)@se_model
    se=[];ranges=[]
    for axis in ['forest','key']:
        v=[]
        for k in q[axis].unique():
            z=prep(q[q[axis]!=k],terms,mode);dd=design0(z,terms,mode,phy)
            if dd is None:continue
            if phy:
                sol=phy_solve(dd,rr)
                if sol is not None:v.append(M@sol[0])
            else:v.append(M@np.linalg.lstsq(dd[0],dd[1],rcond=None)[0])
        if len(v)==q[axis].nunique() and len(v)>=2:
            v=np.array(v);se.append(np.sqrt((len(v)-1)/len(v)*np.sum((v-v.mean(0))**2,axis=0)));ranges.append((v.min(0),v.max(0)))
        else:se.append(np.full(len(b),np.nan));ranges.append((np.full(len(b),np.nan),np.full(len(b),np.nan)))
    row['complete_deletions']=bool(np.isfinite(se).all());err=np.maximum.reduce(se+([se_model] if phy else []));df=min(nf,ns)-1
    if not phy:
        loss=((Y-X@np.linalg.lstsq(X,Y,rcond=None)[0])**2).sum();ss=Y@Y
        zz=X/np.linalg.norm(X,axis=0);vif=np.diag(np.linalg.inv(zz.T@zz));v={}
        for label,j in [('D3',[0]),('D5',[1]),('digits',[0,1])]:
            W=X[:,[i for i in range(len(terms)) if i not in j]];l=((Y-W@np.linalg.lstsq(W,Y,rcond=None)[0])**2).sum();v['partial_'+label]=1-loss/l
        nested.append(dict(**row,R2=1-loss/ss,condition=np.linalg.cond(zz),**v,**{'VIF_'+k:v for k,v in zip(terms,vif)}))
    for i,k in enumerate(names):
        e=err[i];ci=t.ppf(.975,df)*e;pv=2*t.sf(abs(b[i]/e),df) if e>0 and np.isfinite(e) else np.nan
        effects.append(dict(**row,term=k,beta=b[i],lo=b[i]-ci,hi=b[i]+ci,p=pv,forest_delete_min=ranges[0][0][i],forest_delete_max=ranges[0][1][i],species_delete_min=ranges[1][0][i],species_delete_max=ranges[1][1][i]))
    if primary:
        for v in q.itertuples():cohorts.append(dict(mode=mode,sample=sample,guild=guild,method=method,forest=v.forest,block=v.block,key=v.key,center=v.center))
    return q
# Actual recorder or visual observations: never mix open land, above canopy, gap.
o=pd.read_csv(R/'analysis/voice_open_v1/inputs/openness_known.csv').rename(columns={'region':'forest','y':'center'})
o=o.join(H,on='key').dropna(subset=['guild']);o['block']=o.forest+'|'+o.guild
audit=[]
for (kind,reg,how),h in o.groupby(['kind','forest','how']):
    audit.append(dict(domain='observed',source=reg,kind=kind,method=how,rows=len(h),digit=h.d3rel.notna().sum(),complete=len(h.dropna(subset=F)),complete_geometry=len(h.dropna(subset=FW))))
for kind in ['gap','open land','above canopy']:
    h=o[o.kind.eq(kind)];how='recorder' if kind=='gap' else 'all'
    q=analyze(h,'observed',kind,'pooled',how,primary=kind=='gap',rank_outcome=True)
    analyze(h,'observed',kind+'_phylo','pooled',how,phy=True,rank_outcome=True)
    hh=h.dropna(subset=FW);analyze(hh,'observed',kind+'_geometry_matched','pooled',how,rank_outcome=True)
    analyze(hh,'observed',kind+'_geometry','pooled',how,FW,rank_outcome=True)
    analyze(h.assign(block=h.block+'|'+h.family),'observed',kind+'_family','pooled',how,rank_outcome=True)
    for g in ['aerial','fruit','animal_glean']:
        analyze(h[h.guild.eq(g)],'observed',kind,g,how,rank_outcome=True)
# Habitat codes are not observations. Do not infer absence from unlisted categories.
f=read('foraging');codes=[]
for k,g in f[f.attribute.str.startswith('foraging_habitat:')].groupby('accepted_key'):
    typical=set(g.loc[g.value.astype(str).eq('2.0')|g.value.astype(str).eq('2'),'attribute'].str.split(': ').str[-1])
    if typical=={'Open'}:codes.append((k,'AfroBaT',1))
    elif typical=={'Clutter'}:codes.append((k,'AfroBaT',0))
for source,sub0,vals in [('Ospina',f[f.attribute.eq('foraging space')],{'O':1,'N':0}),('Maki',f[f.attribute.eq('guild')&f.source.str.startswith('Maki')],{'Open':1,'Narrow':0}),('Castillo',f[f.attribute.str.startswith('guild (UAI')],{'UAI':1,'CAI':0,'CGI':0})]:
    for k,z0 in sub0.groupby('accepted_key'):
        q=set(z0.value)
        if len(q)==1 and next(iter(q)) in vals:codes.append((k,source,vals[next(iter(q))]))
c=pd.DataFrame(codes,columns=['key','forest','center']).join(H,on='key').dropna(subset=['guild']);c['block']=c.forest+'|'+c.guild
for (reg,cls),h in c.groupby(['forest','center']):
    audit.append(dict(domain='coded',source=reg,kind=str(cls),method='label',rows=len(h),digit=h.d3rel.notna().sum(),complete=len(h.dropna(subset=F)),complete_geometry=len(h.dropna(subset=FW))))
q=c[c.forest.ne('Castillo')]
cc=c.dropna(subset=F).groupby(['forest','guild']).center.agg(rows='size',open='sum',classes='nunique').reset_index();cc['clutter']=cc.rows-cc.open;cc.to_csv(O/'coded_block_coverage.csv',index=False)
analyze(q,'coded','independent_source_codes','pooled','label',primary=True)
analyze(q,'coded','independent_source_codes_phylo','pooled','label',phy=True)
zz=q.dropna(subset=FW);analyze(zz,'coded','geometry_matched','pooled','label');analyze(zz,'coded','geometry','pooled','label',FW)
analyze(q.assign(block=q.block+'|'+q.family),'coded','family','pooled','label')
analyze(c,'coded','including_Castillo_exploratory','pooled','label')
for g in ['aerial','fruit','animal_glean']:analyze(q[q.guild.eq(g)],'coded','independent_source_codes',g,'label')
# Site-level GEDI: raw density contrast reconstructed from frozen standardized bins, then standardized over eligible primary forest set.
ee=env.copy();es=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment_scale.csv',index_col=0)
for m in ['lower','upper','upper30']:ee[m+'_raw']=ee[m]*es.loc[m,'sd']+es.loc[m,'mean']
for lab,top in [('gradient','upper'),('gradient30','upper30')]:
    ee[lab+'_raw']=ee.lower_raw-ee[top+'_raw']
ee['mean_density_raw']=(ee.lower_raw+ee.upper_raw)/2
p0=ee[ee.eligible&ee.support.eq('primary')]
for lab in ['gradient','gradient30','mean_density']:
    s0=p0[lab+'_raw'];ee[lab]=(ee[lab+'_raw']-s0.mean())/s0.std()
ee.to_csv(O/'environment.csv',index=False)
def ge(h,support='primary'):
    z=ee[ee.eligible&ee.support.eq(support)].set_index('forest');return h.join(z[['gradient','gradient30','mean_density']],on='forest',how='inner')
for m in ['capture','acoustic']:
    fg='fruit' if m=='capture' else 'aerial'
    for g in ['pooled']+G:
        h=a[a.method.eq(m)];h=h if g=='pooled' else h[h.guild.eq(g)];z=ge(h)
        q=analyze(z,'GEDI','gradient',g,m,envs=['gradient'],primary=g==fg)
        if g not in ['pooled',fg]:continue
        zz=z.dropna(subset=FW);analyze(zz,'GEDI','geometry_matched',g,m,envs=['gradient']);analyze(zz,'GEDI','geometry',g,m,FW,['gradient'])
        for lab,ee0,zz0 in [('gradient30',['gradient30'],z),('mean_adjusted',['gradient','mean_density'],z),('n20',['gradient'],z[z.n>=20]),('no_BDFFP',['gradient'],z[z.forest.ne('BDFFP')]),('near',['gradient'],ge(h,'near'))]:
            analyze(zz0,'GEDI',lab,g,m,envs=ee0)
# Exact spatial support audit (no interpolation beyond data). Match direct region names explicitly only.
mapping={'Aargau':'Aargau','Bavaria':'Bavarian'}
pd.DataFrame([dict(region=k,kind=v,gedi_forest=mapping.get(k,''),eligible=bool(mapping.get(k,'') in p0.forest.values)) for k,v in o[['forest','kind']].drop_duplicates().itertuples(index=False,name=None)]).to_csv(O/'observed_gedi_overlap.csv',index=False)
lr=read('layer_records');lh=lr[lr.landscape_id.isin(p0.forest)&lr.method.isin(['capture','acoustic'])&lr.height_lo_m.notna()&lr.height_hi_m.notna()].copy()
lh=lh.join(H[F],on='accepted_key');lh['height_support']=lh.height_lo_m.ge(0)&lh.height_hi_m.le(35);lh['known_effort']=lh.effort.gt(0)
ha=[]
for (source,forest,method,primary),g in lh.groupby(['source_id','landscape_id','method','primary_representation']):
    z=g[g.height_support&g.known_effort&g['count'].notna()].dropna(subset=F)
    n=z.groupby(['panel','accepted_key']).layer.nunique();ha.append(dict(source=source,forest=forest,method=method,primary=primary,rows=len(g),height_supported_rows=int(g.height_support.sum()),known_effort_rows=int(g.known_effort.sum()),complete_traits_rows=len(g.dropna(subset=F)),eligible_species_two_layers=z.merge(n[n>=2].rename('L').reset_index(),on=['panel','accepted_key']).accepted_key.nunique()))
pd.DataFrame(ha).to_csv(O/'height_support.csv',index=False)
for lab,patt in [('tracking','tracked time:'),('mangrove','mangrove passes:'),('EuroBaTrait','eurobatrait: CriticalFeedingAreas')]:
    hh=f[f.attribute.str.startswith(patt)].drop_duplicates('accepted_key').join(H,on='accepted_key')
    audit.append(dict(domain='other',source=lab,kind='coverage_only',method='mixed',rows=len(hh),digit=hh.d3rel.notna().sum(),complete=len(hh.dropna(subset=F)),complete_geometry=len(hh.dropna(subset=FW))))
V=pd.DataFrame(effects);V['p_holm']=np.nan
ii=V.index[V.primary&V.term.isin(['d3rel','d5rel','d3rel@gradient','d5rel@gradient'])&V.p.notna()];ii=V.loc[ii].sort_values('p').index
V.loc[ii,'p_holm']=np.minimum(1,np.maximum.accumulate(V.loc[ii,'p'].to_numpy()*np.arange(8,8-len(ii),-1)))
pd.DataFrame(coverage).to_csv(O/'coverage.csv',index=False);V.to_csv(O/'effects.csv',index=False);pd.DataFrame(nested).to_csv(O/'nested.csv',index=False);pd.DataFrame(cohorts).to_csv(O/'cohorts.csv',index=False);pd.DataFrame(audit).to_csv(O/'source_coverage.csv',index=False)
print(pd.DataFrame(coverage).query('primary').to_string(index=False));print(V[V.primary&V.term.str.startswith(('d3','d5','D3'))][['mode','sample','guild','method','term','beta','lo','hi','p','p_holm']].to_string(index=False))
