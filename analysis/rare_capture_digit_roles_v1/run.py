"""Exact grouped count models, effort offset and rare-observation sensitivity."""
from pathlib import Path
here=Path(__file__).resolve().parent
parent=here.parent/'digit_functional_roles_v2'/'run.py'
exec(compile(parent.read_text().split('# Main all-forest position and structural response:')[0],str(parent),'exec'))
from scipy.special import expit
inputs.append(parent)
src=load('analysis/ct_segment_roles_v1/total_traits.csv')
alltraits=U.join(src[src.dataset.eq('union_total')].set_index('key')[['t3','t5']])
Lr=read('layer_records')
ii=['landscape_id','source_id','panel','accepted_key']
z=Lr[(Lr.method=='capture')&(Lr.tier=='A')&(Lr.primary_representation==1)&(Lr.n_layers==2)].copy()
audit=[]
for key,g in z.groupby(ii,dropna=False):
    why=''
    if pd.isna(key[-1]):why='unresolved'
    elif key[0]=='Morro_do_Elefante' or key[1]=='A:Madre_Selva_2012':why='prior excluded'
    elif len(g)!=2 or set(g.layer)!=set(['lower','upper']):why='ambiguous_or_incomplete_pair'
    elif not (g['count'].notna().all() and (g['count']>=0).all() and (g['count']%1==0).all()):why='missing_or_noninteger_count'
    elif not (g.effort.notna().all() and (g.effort>0).all()):why='missing_effort'
    elif g['count'].sum()==0:why='zero_total'
    row=dict(zip(ii,key));row['reason']=why or 'eligible'
    if not why:
        j=g.set_index('layer')
        row.update(lower_n=int(j.loc['lower','count']),upper_n=int(j.loc['upper','count']),lower_e=j.loc['lower','effort'],upper_e=j.loc['upper','effort'])
    audit.append(row)
audit=pd.DataFrame(audit);audit.to_csv(O/'pair_audit.csv',index=False)
r=audit[audit.reason=='eligible'].rename(columns={'landscape_id':'forest','accepted_key':'key'}).copy()
r['n']=r.lower_n+r.upper_n;r['offset']=np.log(r.lower_e/r.upper_e)
r['lower_share']=(r.lower_n/r.lower_e)/(r.lower_n/r.lower_e+r.upper_n/r.upper_e)
r['block0']=r.forest+'|'+r.source_id+'|'+r.panel
r=r.join(alltraits,on='key')
r=r[r.family.eq('Phyllostomidae')&r.guild.isin(G)].copy()
r.to_csv(O/'eligible_pairs.csv',index=False)
print(audit.reason.value_counts().to_string(),flush=True)
print('phyllostomid eligible',len(r),r.forest.nunique(),r.key.nunique(),flush=True)
# Exact expected-count synthetic sign/effort reciprocity.
xx=np.array([-1.,0.,1.,-1.,0.,1.]);off=np.array([1,1,1,-2,-2,-2.])
dd=np.column_stack([np.ones(6),xx])
yy=expit(dd@np.array([.2,.7])+off)
def binom_fit(X,y,n,offset,w):
    # Concave grouped binomial log likelihood, Newton with monotone backtracking.
    b=np.zeros(X.shape[1])
    def ll(b):
        eta=X@b+offset
        return np.sum(w*(y*eta-n*np.logaddexp(0,eta)))
    for it in range(120):
        eta=X@b+offset;p=expit(eta)
        H=X.T@((w*n*p*(1-p))[:,None]*X)
        grad=X.T@(w*(y-n*p))
        try:step=np.linalg.solve(H,grad)
        except np.linalg.LinAlgError:return None
        if not np.isfinite(step).all():return None
        if np.max(np.abs(step))<1e-8:
            try:se=np.sqrt(np.diag(np.linalg.inv(H)))
            except np.linalg.LinAlgError:return None
            return b,se,-2*ll(b)
        v=ll(b);alpha=1.
        while alpha>1e-10 and ll(b+alpha*step)<v-1e-9:alpha*=.5
        b=b+alpha*step
        if np.max(abs(b))>30:return None
    return None
g=binom_fit(dd,yy,np.ones(6),off,np.ones(6))
h=binom_fit(dd,1-yy,np.ones(6),-off,np.ones(6))
assert np.allclose(g[0],[.2,.7],atol=1e-7) and np.allclose(h[0],-g[0],atol=1e-7)
base=['t3','t5','mass'];full=base+['peak','band','ar','wl']
coverage=[];effects=[];deletions=[];matched=[];phy=[]
def prepare(h,cols):
    q=h.dropna(subset=cols+['lower_share']).copy()
    q=q[q.groupby('block').key.transform('nunique')>=2].copy()
    z=q.groupby('block')[['lower_n','upper_n']].transform('sum')
    return q[(z>0).all(axis=1)].reset_index(drop=True)
def model(q,cols,weight):
    if not len(q):return None
    cx=q[cols].to_numpy();cx=cx-cx.mean(0)
    X=np.column_stack([cx,pd.get_dummies(q.block,dtype=float).to_numpy()])
    if len(q)-X.shape[1]<2 or np.linalg.matrix_rank(X)<X.shape[1]:return None
    w=np.ones(len(q)) if weight=='counts' else q.n.sum()/q.forest.nunique()/q.groupby('forest').n.transform('sum').to_numpy()
    g=binom_fit(X,q.lower_n.to_numpy(),q.n.to_numpy(),q.offset.to_numpy(),w)
    if g is None:return None
    b,se,neg2ll=g
    if not np.isfinite(b).all() or np.max(abs(b[:len(cols)]))>10:return None
    return b[:len(cols)],se[:len(cols)],neg2ll

def fit(h,cohort,model_name,cols,threshold,weight='counts',sample='available',dataset='union_total',primary=False,phylo=False):
    q=prepare(h[h.n.ge(threshold)],cols)
    row=dict(cohort=cohort,model=model_name,threshold=threshold,weight=weight,sample=sample,dataset=dataset,primary=primary,rows=len(q),forests=q.forest.nunique(),species=q.key.nunique(),blocks=q.block.nunique(),captures=int(q.n.sum()),rare_rows=int(q.n.lt(10).sum()),fit=False,complete_deletions=False,status='insufficient_support')
    coverage.append(row)
    if row['forests']<4 or row['species']<max(10,len(cols)+3):return q
    X=np.column_stack([q[cols].to_numpy()-q[cols].to_numpy().mean(0),pd.get_dummies(q.block,dtype=float).to_numpy()])
    row['status']='rank_or_df' if len(q)-X.shape[1]<2 or np.linalg.matrix_rank(X)<X.shape[1] else 'nonconvergence_or_extreme'
    m=model(q,cols,weight)
    if m is None:return q
    b,se,dev=m;row['fit']=True;row['status']='fitted'
    jjs=[]
    for axis in ['forest','key']:
        zz=[]
        for k in sorted(q[axis].unique()):
            v=prepare(q[q[axis]!=k],cols)
            out=model(v,cols,weight)
            if out is not None:
                zz.append(out[0])
                if primary:
                    for term,coef in zip(cols,out[0]):deletions.append(dict(**row,axis=axis,excluded=k,term=term,beta=coef))
        if len(zz)==q[axis].nunique() and len(zz)>=3:
            z=np.array(zz); jjs.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)))
        else:jjs.append(np.repeat(np.nan,len(cols)))
    row['complete_deletions']=bool(np.isfinite(jjs).all())
    err=np.maximum.reduce([se]+jjs);df=min(row['forests'],row['species'])-1
    ci=t.ppf(.975,df)*err;p=2*t.sf(abs(b/err),df)
    for i,c in enumerate(cols):
        effects.append(dict(**row,term=c,beta=b[i],lo=b[i]-ci[i],hi=b[i]+ci[i],p=p[i],se_model=se[i],se_forest=jjs[0][i],se_species=jjs[1][i],neg2loglik=dev))
    for v in q.itertuples():matched.append(dict(**row,forest=v.forest,block=v.block,key=v.key,n=v.n,lower_n=v.lower_n,upper_n=v.upper_n,lower_e=v.lower_e,upper_e=v.upper_e))
    if phylo:
        z=prepare(prep(q,cols,'lower_share',ix,[]),cols)
        fit(z,cohort,model_name,cols,threshold,weight,sample='same_phylo_rows',dataset=dataset)
        ds=design(z,cols,'lower_share',ix,K,[])
        o=gls(ds)
        if o is not None:
            pb,ps,rat,conv,*_=o
            jj=[]
            for axis in ['forest','key']:
                vals=[]
                for k in sorted(z[axis].unique()):
                    v=prep(z[z[axis]!=k],cols,'lower_share',ix,[])
                    a1=gls(design(v,cols,'lower_share',ix,K,[],min_df=2),rat)
                    if a1 is not None:vals.append(a1[0])
                if len(vals)==z[axis].nunique() and len(vals)>=3:
                    v=np.array(vals);jj.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0)))
                else:jj.append(np.repeat(np.nan,len(cols)))
            pp=np.maximum.reduce([ps]+jj) if conv else np.repeat(np.nan,len(cols))
            lim=t.ppf(.975,min(z.forest.nunique(),z.key.nunique())-1)*pp
            for c,bb,lo,hi in zip(cols,pb,pb-lim,pb+lim):phy.append(dict(**row,phy_rows=len(z),phy_forests=z.forest.nunique(),phy_species=z.key.nunique(),term=c,beta=bb,lo=lo,hi=hi,converged=conv,variance_iid=rat[0],variance_phy=rat[1]))
    return q
for cohort in ['nonfruit_within','within','fruit','nonfruit_broad']:
    h=r.copy()
    if cohort.startswith('nonfruit'):h=h[h.guild.ne('fruit')].copy()
    if cohort=='fruit':h=h[h.guild.eq('fruit')].copy()
    h['block']=h.block0+'|'+h.family
    if not cohort.endswith('broad'):h['block']+='|'+h.guild
    for n0 in [1,5,10,20]:
        fit(h,cohort,'size',base,n0,primary=cohort=='nonfruit_within' and n0==1,phylo=n0 in [1,10])
    for n0 in [1,10]:
        q=fit(h,cohort,'full',full,n0,phylo=n0==1)
        fit(q,cohort,'size',base,n0,sample='same_full_rows')
    fit(h,cohort,'size',base,1,weight='forest_equal')
    for sn in ['ct_total','previous_total']:
        h1=h.drop(columns=['t3','t5']).join(src[src.dataset.eq(sn)].set_index('key')[['t3','t5']],on='key')
        fit(h1,cohort,'size',base,1,dataset=sn)
    print(cohort,'done',flush=True)
C=pd.DataFrame(coverage);E=pd.DataFrame(effects);E['p_holm']=np.nan
p=E.loc[E.primary&E.term.isin(['t3','t5'])&E.p.notna(),'p'].sort_values()
if len(p)==2:E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*[2,1]))
for nm,val in [('coverage',C),('effects',E),('matched_rows',pd.DataFrame(matched)),('deletions',pd.DataFrame(deletions)),('phylo',pd.DataFrame(phy))]:val.to_csv(O/(nm+'.csv'),index=False)
inputs.extend([O/'run.py',O/'PLAN.md'])
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print(C[['cohort','model','threshold','weight','sample','dataset','rows','forests','species','captures','fit','complete_deletions']].to_string(index=False))
print(E[E.primary].to_string(index=False))
print('PASS',len(C),C.fit.sum(),len(E),flush=True)
