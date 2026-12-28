"""Matched region-species axes using explicit observation rows, no habitat guild labels as outcomes."""
from pathlib import Path
src=Path(__file__).resolve().parent.parent/'digit_open_clutter_macro_v1/run.py'
exec(compile(src.read_text().split('coverage=[];effects=[];nested=[];cohorts=[]')[0],str(src),'exec'))
from scipy.stats import spearmanr
lr=read('layer_records');fs=read('forest_structure');rows=[]
def add(reg,key,vertical,horizontal,n,ng,active,**kw):
    rows.append(dict(forest=reg,key=key,vertical=vertical,horizontal=horizontal,n=n,ng=ng,active=active,**kw))
def div(x,y):return x/y if y>0 else np.nan
# Same Aargau species, shared ground denominator explicitly recorded.
x=lr[lr.source_id.eq('A:acoustic_Aargau')&lr.accepted_key.notna()].pivot(index='accepted_key',columns='layer',values='count')
g=lr[lr.source_id.eq('A2:aargau_gap_ground')&lr.accepted_key.notna()].set_index('accepted_key')['count']
for k,v in x.join(g.rename('gap'),how='inner').iterrows():
    add('Aargau',k,div(v.upper,v.upper+v.lower),div(v.gap,v.gap+v.lower),v.upper+v.lower,v.gap+v.lower,np.nan,lower=v.lower,upper=v.upper,gap=v.gap,source='A:acoustic_Aargau + A2:aargau_gap_ground',horizontal_alt=np.nan,vertical_alt=np.nan)
# Apennines explicit station×layer openness measurements; no imputing missing counts/effort.
x=lr[lr.source_id.eq('A2:cistrone_plots')&lr.accepted_key.notna()].copy()
y=fs[fs.variable.eq('open_percent')&fs.site.str.startswith('Apennines Plot ')].copy();y[['station','layer']]=y.site.str.extract(r'Apennines (Plot \d+) (ground|canopy)$')
assert len(y)==40 and not y[['station','layer']].duplicated().any()
x=x.merge(y[['station','layer','value']],on=['station','layer'],how='inner',validate='many_to_one')
for k,q in x.groupby('accepted_key'):
    if q[['station','layer']].duplicated().any():continue
    a0=q[q.layer.eq('ground')];b0=q[q.layer.eq('canopy')]
    if len(a0)!=20 or len(b0)!=20 or a0['count'].isna().any() or b0['count'].isna().any():continue
    ng=a0['count'].sum();nu=b0['count'].sum()
    def corr(z):return spearmanr(z['count'],z.value).statistic if z['count'].nunique()>1 else np.nan
    h=corr(a0);h2=corr(b0);add('Apennines',k,div(nu,ng+nu),h,ng+nu,ng,int(a0['count'].gt(0).sum()),lower=ng,upper=nu,gap=np.nan,source='A2:cistrone_plots + forest_structure open_percent',horizontal_alt=h2,vertical_alt=np.nan)
# Belarus matched nights × layer cells, no duplicating legacy panels.
x=lr[lr.source_id.eq('A2:belarus_matched_nights')&lr.accepted_key.notna()].copy()
for k,q in x.groupby('accepted_key'):
    if q[['period','panel','layer']].duplicated().any():continue
    if len(q)!=42 or q['count'].isna().any() or q.period.nunique()!=7:continue
    v=q.pivot_table(index='panel',columns='layer',values='count',aggfunc='sum')
    if set(v.index)!=set(['gap','closed canopy']) or set(v.columns)!=set(['low','mid','high']):continue
    lo=v.loc['closed canopy','low'];ga=v.loc['gap','low'];n=v.to_numpy().sum();hi=v.high.sum()
    add('Belarus',k,div(hi,n),div(ga,ga+lo),n,ga+lo,np.nan,lower=lo,upper=hi,gap=ga,source='A2:belarus_matched_nights',horizontal_alt=div(v.loc['gap',['low','mid']].sum(),v[['low','mid']].to_numpy().sum()),vertical_alt=div(v.loc['closed canopy','high'],v.loc['closed canopy'].sum()))
raw=pd.DataFrame(rows).join(H,on='key');o=pd.read_csv(R/'analysis/voice_open_v1/inputs/openness_known.csv').query("kind=='gap'").rename(columns={'region':'forest','y':'published_horizontal'})
raw=raw.merge(o[['forest','key','published_horizontal']],on=['forest','key'],how='left',validate='one_to_one');raw.to_csv(O/'paired_endpoints.csv',index=False)
raw['block']=raw.forest+'|'+raw.guild
def screen(h,cols):
    z=h.dropna(subset=cols+['vertical','horizontal','guild','block']);return z[z.groupby('block').key.transform('nunique')>=2].reset_index(drop=True)
def filter0(h,n=10,ng=5,active=3):return h[h.n.ge(n)&h.ng.ge(ng)&(h.active.isna()|h.active.ge(active))]
def rank0(z):
    for c in ['vertical','horizontal']:z[c+'_r']=z.groupby('block')[c].transform(lambda s:(rankdata(s)-1)/(len(s)-1)-.5)
    z['difference_r']=z.vertical_r-z.horizontal_r
    return z
effects=[];coverage=[];cohorts=[];cor=[]
def design(z,cols):
    w=1/np.sqrt(z.groupby('forest').key.transform('size').to_numpy(float));D=pd.get_dummies(z.block,dtype=float).to_numpy()*w[:,None];N=np.c_[z[cols].to_numpy(),z[['vertical_r','horizontal_r','difference_r']].to_numpy()]*w[:,None]
    b,_,rank,_=np.linalg.lstsq(D,N,rcond=1e-10);X=(N-D@b)[:,:len(cols)];Y=(N-D@b)[:,len(cols):]
    if len(z)-rank-len(cols)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(cols):return None
    return np.linalg.lstsq(X,Y,rcond=None)[0]
def analyze(h,lab,cols=F,phy=False):
    z=rank0(screen(h[h.key.isin(ix)] if phy else h,cols));nf=z.forest.nunique();ns=z.key.nunique()
    row=dict(sample=lab,phy=phy,model='+'.join(cols),raw_rows=len(h),rows=len(z),forests=nf,species=ns,blocks=z.block.nunique(),fit=False,complete_deletions=False);coverage.append(row)
    for reg,q in z.groupby('forest'):
        cor.append(dict(sample=lab,phy=phy,forest=reg,rows=len(q),rho=spearmanr(q.vertical_r,q.horizontal_r).statistic if q.vertical_r.nunique()>1 and q.horizontal_r.nunique()>1 else np.nan))
    if lab=='primary' and not phy:
        for v in z.itertuples():cohorts.append(dict(forest=v.forest,key=v.key,guild=v.guild,vertical=v.vertical,horizontal=v.horizontal,vertical_r=v.vertical_r,horizontal_r=v.horizontal_r,difference_r=v.difference_r,n=v.n,ng=v.ng))
    if nf<3 or ns<10:return z
    def fit(q,rr=None):
        if not phy:return design(q,cols),None
        bb=[];rr0=[]
        for j,c in enumerate(['vertical_r','horizontal_r','difference_r']):
            dd=phy_design(q,cols,c,ix,K);sol=phy_solve(dd,None if rr is None else rr[j])
            if sol is None or not sol[3]:return None,None
            bb.append(sol[0]);rr0.append(sol[2])
        return np.array(bb).T,rr0
    b,rr=fit(z)
    if b is None:return z
    row['fit']=True
    if not phy:assert np.allclose(b[:,0]-b[:,1],b[:,2])
    ses=[];ranges=[]
    for axis in ['forest','key']:
        v=[]
        for k in z[axis].unique():
            q=screen(z[z[axis]!=k],cols);bb,_=fit(q,rr)
            if bb is not None:v.append(bb)
        if len(v)==z[axis].nunique() and len(v)>=2:
            v=np.array(v);ses.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0)));ranges.append((v.min(0),v.max(0)))
        else:ses.append(np.full_like(b,np.nan));ranges.append((np.full_like(b,np.nan),np.full_like(b,np.nan)))
    row['complete_deletions']=bool(np.isfinite(ses).all());se=np.maximum.reduce(ses);df=min(nf,ns)-1
    for i,c in enumerate(cols):
        for j,y in enumerate(['vertical','horizontal','difference']):
            ci=t.ppf(.975,df)*se[i,j];p=2*t.sf(abs(b[i,j]/se[i,j]),df) if se[i,j]>0 and np.isfinite(se[i,j]) else np.nan
            effects.append(dict(**row,axis=y,term=c,beta=b[i,j],lo=b[i,j]-ci,hi=b[i,j]+ci,p=p,region_delete_min=ranges[0][0][i,j],region_delete_max=ranges[0][1][i,j],species_delete_min=ranges[1][0][i,j],species_delete_max=ranges[1][1][i,j]))
    return z
q=filter0(raw);z=analyze(q,'primary');analyze(q,'primary_phylo',phy=True)
w=q.dropna(subset=FW);analyze(w,'geometry_matched');analyze(w,'geometry',FW)
analyze(q.assign(block=q.block+'|'+q.family),'family')
analyze(filter0(raw,1,1,1),'all_activity');analyze(filter0(raw,20,10,3),'n20')
analyze(q.assign(horizontal=q.published_horizontal),'published_horizontal')
for reg in ['Aargau','Apennines','Belarus']:analyze(q[q.forest.ne(reg)],'without_'+reg)
for label,reg,col,target in [('Apennines_canopy','Apennines','horizontal_alt','horizontal'),('Belarus_low_mid','Belarus','horizontal_alt','horizontal'),('Belarus_closed_vertical','Belarus','vertical_alt','vertical')]:
    w=q.copy();w.loc[w.forest.eq(reg),target]=w.loc[w.forest.eq(reg),col];analyze(w,label)
# Exploratory sensitivities on relaxed activity cohort, never replace primary gate.
w0=filter0(raw,1,1,1)
analyze(w0,'all_activity_phylo',phy=True)
analyze(w0.dropna(subset=FW),'all_activity_geometry_matched')
analyze(w0.dropna(subset=FW),'all_activity_geometry',FW)
analyze(w0.assign(horizontal=w0.published_horizontal),'all_activity_published_horizontal')
for label,reg,col,target in [('Apennines_canopy','Apennines','horizontal_alt','horizontal'),('Belarus_low_mid','Belarus','horizontal_alt','horizontal'),('Belarus_closed_vertical','Belarus','vertical_alt','vertical')]:
    w=w0.copy();w.loc[w.forest.eq(reg),target]=w.loc[w.forest.eq(reg),col];analyze(w,'all_activity_'+label)
w=w0.copy();m=w.forest.eq('Apennines');w.loc[m,'horizontal']=(w.loc[m,'horizontal']+w.loc[m,'horizontal_alt'])/2;analyze(w,'all_activity_Apennines_mean_correlations')
C0=pd.DataFrame(coverage);V=pd.DataFrame(effects);V['p_holm']=np.nan
i=V.index[V['sample'].eq('primary')&V.axis.eq('difference')&V.term.isin(['d3rel','d5rel'])&V.p.notna()];i=V.loc[i].sort_values('p').index
V.loc[i,'p_holm']=np.minimum(1,np.maximum.accumulate(V.loc[i,'p'].to_numpy()*np.arange(2,2-len(i),-1)))
C0.to_csv(O/'coverage.csv',index=False);V.to_csv(O/'effects.csv',index=False);pd.DataFrame(cohorts).to_csv(O/'cohorts.csv',index=False);pd.DataFrame(cor).to_csv(O/'rank_correlations.csv',index=False)
print(C0.to_string(index=False));print(V[V['sample'].eq('primary')&V.term.isin(['d3rel','d5rel'])].to_string(index=False))
